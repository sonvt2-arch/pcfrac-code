"""
Benchmark A -- single-edge-notched tension, phase-field, DOLFINx 0.11.

Purpose
-------
This is the first run, and its job is NOT to produce a nice crack picture. It
is to answer one question:

    is the peak load INSENSITIVE to the regularisation length?

A cohesive (Wu / Lorentz) degradation function is built so that the peak
stress equals the prescribed tensile strength f_t regardless of ell.  The
classical AT2 model is not: its peak stress scales roughly as 1/sqrt(ell).

So the acceptance test is a CONTRAST, which is much stronger than a single
number:

    MODEL = "AT2"  ->  peak load must MOVE when ell is halved
    MODEL = "WU"   ->  peak load must NOT move (within ~5 %)

If both move, the cohesive normalisation a1 is wrong.  If neither moves, the
damage field is probably not developing at all.  Either way you learn what is
broken before a campaign is built on it.

Units: mm, N, MPa.

Run:
    python benchmark_A.py --model WU  --ell 0.02
    python benchmark_A.py --model WU  --ell 0.01
    python benchmark_A.py --model AT2 --ell 0.02
    python benchmark_A.py --model AT2 --ell 0.01
"""
import argparse
import numpy as np
import ufl
from mpi4py import MPI
from petsc4py import PETSc

import dolfinx
from dolfinx import fem, mesh, io
from dolfinx.fem import functionspace, Function, Constant, dirichletbc, locate_dofs_topological

# ---------------------------------------------------------------- API shims
# DOLFINx moved these between releases.  Fail loudly with the version if
# neither location works, rather than silently doing something else.
try:
    from dolfinx.fem.petsc import LinearProblem
except ImportError as e:                                       # pragma: no cover
    raise SystemExit(f"LinearProblem not found (dolfinx {dolfinx.__version__}): {e}")

from dolfinx.fem.petsc import NonlinearProblem
import inspect as _inspect
# In DOLFINx 0.11 NonlinearProblem takes petsc_options_prefix and solves itself
# through PETSc SNES; in earlier releases it was a plain problem driven by
# dolfinx.nls.petsc.NewtonSolver.  Detect which, rather than assume.
_SNES_STYLE = "petsc_options_prefix" in _inspect.signature(
    NonlinearProblem.__init__).parameters
if not _SNES_STYLE:
    from dolfinx.nls.petsc import NewtonSolver

try:
    from dolfinx.fem import set_bc as _set_bc
except ImportError:
    from dolfinx.fem.petsc import set_bc as _set_bc


# ---------------------------------------------------------------- parameters
p = argparse.ArgumentParser()
p.add_argument("--model", choices=["AT2", "WU", "AT1"], default="WU")
p.add_argument("--ell", type=float, default=0.02, help="mm")
p.add_argument("--nx", type=int, default=0, help="0 = choose from ell")
p.add_argument("--steps", type=int, default=60)
p.add_argument("--maxstagg", type=int, default=200,
               help="tran so vong so le moi buoc (mac dinh 200 = hanh vi cu)")
p.add_argument("--umax", type=float, default=0.0,
               help="mm; 0 = 3 x the cohesive opening 2Gc/ft")
p.add_argument("--u1", type=float, default=0.0,
               help="end of the FINE loading stage; 0 = 4 x elastic limit")
p.add_argument("--n1", type=int, default=40,
               help="steps in the fine stage (resolves the peak)")
p.add_argument("--grip", choices=["clamp", "pin"], default="clamp",
               help="clamp: u_x = 0 tren ca hai canh ngam (mac dinh); "
                    "pin: mot nut goc, hanh vi truoc 25/9/2026")
p.add_argument("--notchw", type=float, default=0.05,
               help="notch HALF thickness in mm, held fixed across ell")
p.add_argument("--split", choices=["amor", "vol", "full", "spectral", "amor3d"], default="amor",
               help="phep tach nang luong; vol va full chi de chan doan")
p.add_argument("--pores", default=None,
               help="tep pores.npz; ap d = 1 tren vung lo rong")
p.add_argument("--sharpnotch", action="store_true",
               help="vet khia sac: mot hang nut thay cho dai notchw")
p.add_argument("--plane", choices=["strain", "stress"],
               default="strain")
p.add_argument("--hspace", choices=["dg0", "cg1", "cg1l2", "cg1avg", "quad", "cg1nmax", "cg1nmean", "dg1nut", "cg1nmax_xtip"],
               default="dg0",
               help="khong gian cua H va psi+: dg0 la ban da sua; cg1 tai lap "
                    "dung ban TRUOC khi sua (chi de do tat, khong dung cho ket qua); "
                    "cg1l2: psi+ chieu L2 len Q1/P1; cg1avg: psi+ tren DG0 roi trung "
                    "binh ve nut theo dien tich; quad: H tai diem cau phuong Gauss 2x2")
p.add_argument("--load", choices=["tension", "shear", "surfing"], default="tension",
               help="tension: SENT (keo u_y canh tren); shear: SENS (u_x canh tren, "
                    "u_y = 0 canh tren, canh duoi ngam hai phuong); --grip bo qua khi shear")
# --load surfing (vong 12-G, 10/12/2026): bai toan "surfing" (Hossain, Hsueh, Bourdin,
# Bhattacharya 2014).  Toan bien ngoai [0,1]^2 dat u = truong chuyen vi dau khe Mode I
# LEFM tam (xc, 0.5), xc = 0.5 + surf_da*max(0, buoc - surf_nr), K tang tuyen tinh tu 0
# den K_ap trong surf_nr buoc dau.  K_ap^2/E' = surf_g * Gc (surf_g <= 0: 1 + h/(2 ell)).
# Do G bang tich phan J dang mien quanh mui nut (tu truong d).  Chi dung voi --notch geom.
p.add_argument("--surf-g", dest="surf_g", type=float, default=0.0,
               help="surfing: K_ap^2/E' = surf_g*Gc; <= 0 -> 1 + h/(2 ell)")
p.add_argument("--surf-da", dest="surf_da", type=float, default=0.0,
               help="surfing: buoc dich tam truong K moi buoc tai (mm); <= 0 -> ell/4")
p.add_argument("--surf-nr", dest="surf_nr", type=int, default=10,
               help="surfing: so buoc tang K tai xc = 0.5 truoc khi dich")
p.add_argument("--ckpt", default=None,
               help="thu muc diem kiem; ghi trang thai sau moi buoc tai")
p.add_argument("--ckpt-mid", dest="ckpt_mid", type=int, default=0,
               help="N > 0: trong mot buoc, moi N vong staggered ghi diem kiem GIUA buoc "
                    "(d, H, so vong) de --resume chay tiep dung vong do")
p.add_argument("--resume", action="store_true",
               help="chay tiep tu diem kiem chung moi nhat (phai cung so nhan)")
p.add_argument("--jitter", type=float, default=0.0,
               help="nhieu luoi: dich nut trong toi da FRAC*h theo x va y; 0 = tat "
                    "(giu nguyen ket qua cu tung bit)")
p.add_argument("--seed", type=int, default=0,
               help="hat giong cua nhieu luoi (chi dung khi --jitter > 0)")
p.add_argument("--cell", choices=["quad", "tri"], default="quad",
               help="quad: tu giac Q1 (mac dinh, giu nguyen ket qua cu tung bit); "
                    "tri: tam giac P1, moi o vuong nx x nx chia cheo chu thap (crossed)")
p.add_argument("--E", type=float, default=None,
               help="mo dun Young (MPa); mac dinh 25000 nhu cu (vong 3, nghien cuu H)")
p.add_argument("--nu", type=float, default=None, help="he so Poisson; mac dinh 0.20")
p.add_argument("--Gc", type=float, default=None, help="N/mm; mac dinh 0.016")
p.add_argument("--ft", type=float, default=None,
               help="(vong 12-E) cuong do keo f_t (MPa); khong dat thi 3.5 nhu cu, duong cu trung tung byte")
p.add_argument("--phanhoach", choices=["mac-dinh", "do-thi", "dai-x", "dai-y"],
               default="mac-dinh",
               help="mac-dinh: create_unit_square nhu cu (giu nguyen ket qua cu tung bit); "
                    "do-thi: tu dung cung luoi Q1 bang create_mesh + bo phan hoach do thi mac "
                    "dinh cua DOLFINx (ghost lop mat); dai-x / dai-y: chia phan tu thanh dai "
                    "doc (theo x) / ngang (theo y) bang nhau theo tam phan tu, ghost lop mat "
                    "(vong 9-S, 13/11/2026)")
p.add_argument("--xao", type=int, default=0,
               help="(chi khi --phanhoach khac mac-dinh) hoan vi ngau nhien thu tu phan tu "
                    "dau vao voi hat giong XAO; 0 = thu tu hang (j, i)")
p.add_argument("--notch", choices=["hang-nut", "geom", "round"], default="hang-nut",
               help="hang-nut (mac dinh): vet khia = d = 1 tren nut nhu cu; geom: khe ho "
                    "hinh hoc that (tach nut doc y = 0.5, x < 0.5), khong dat d = 1; "
                    "round (vong 12-B): khia chu U day tron ban kinh --rho, dinh day (0.5, 0.5)")
p.add_argument("--rho", type=float, default=0.02,
               help="(chi --notch round) ban kinh day khia tron, mm; phai la boi so cua h = 1/nx")
p.add_argument("--do-B", dest="do_B", default=None,
               help="(vong 11-B) thu muc ghi chan doan: ban do nguoi ghi sau, bat doi xung "
                    "A cua H/psi+ quanh y = 0.5, dinh nut moi buoc (code/vong11B.py); "
                    "tat thi khong doi gi")
p.add_argument("--ghi-nguoc", dest="ghi_nguoc", action="store_true",
               help="(vong 11-B, chi --hspace cg1, can --do-B) noi suy nut ghi de theo thu tu "
                    "o NGUOC: nguoi ghi sau thanh nguoi ghi dau")
p.add_argument("--dung-buoc", dest="dung_buoc", type=int, default=0,
               help="(vong 11-B, chan doan) dung sau buoc N (giu nguyen buoc tai cua --steps); 0 = tat")
p.add_argument("--dung-tip", dest="dung_tip", type=float, default=12.0,
               help="(vong 11-B) dung khi a_tip >= DUNG_TIP * ell va da sut >= 10 %%")
p.add_argument("--khong-lich-su", dest="khong_lich_su", action="store_true",
               help="(vong 12-M) bo max theo thoi gian: H := psi+ hien tai moi vong so le "
                    "(van giu rang buoc d >= d_cu); mac dinh tat = hanh vi cu")
p.add_argument("--duong-tai", dest="duong_tai", default=None,
               help="(vong 13-S) tai chu ky 'UA,UB,NC': theo duong tai cu toi diem gan UA nhat, do tuyen tinh "
                    "ve UB trong NC buoc, tai lai ve diem do trong NC buoc, roi tiep duong cu; mac dinh tat")
p.add_argument("--maxbad", type=int, default=20,
               help="dung khi so lan giai hu hong that bai vuot so nay (mac dinh 20 nhu cu). "
                    "Vong 11-A: nx 800 that bai SNES=-5 (het 40 vong, phan du ~1e-9 > atol 1e-10) "
                    "ngay o giai doan dan hoi; nang nguong de chay tiep, bo giai giu nguyen")
p.add_argument("--dmaxit", type=int, default=40,
               help="(vong 11-C) tran so vong SNES/Newton cua bai toan hu hong (mac dinh 40 nhu cu). "
                    "Vong 11-A nx800: nhieu buoc SNES=-5 (het 40 vong); co nay de kiem anh huong toi dinh tai")
p.add_argument("--refine-tip", dest="refine_tip", type=float, default=0.0,
               help="(vong 12-A, chi --notch geom) ban kinh R (mm) vung lam min quanh mui khe (0.5, 0.5): "
                    "luoi Q1 tich tenxo phan cap, buoc h/2^k trong |x-0.5|, |y-0.5| <= R (R lam tron "
                    "ve boi so h = 1/nx); 0 = tat (luoi deu nhu cu)")
p.add_argument("--refine-levels", dest="refine_levels", type=int, default=0,
               help="(vong 12-A) so cap lam min k: buoc mui khe = (1/nx)/2^k; k = 0 tai lap luoi deu")
p.add_argument("--refine-band", dest="refine_band", type=int, default=2,
               help="(vong 12-A) be rong moi dai chuyen tiep (so o luoi tho 1/nx) giua hai cap")
p.add_argument("--refine-box", dest="refine_box", default=None,
               help="(vong 14-B, chi --notch geom) 'X0,X1,HY': luoi Q1 tich tenxo, buoc (1/nx)/2^k "
                    "(k = --refine-levels) trong X0 <= x <= X1, |y-0.5| <= HY; tat = nhu cu")
p.add_argument("--do-D", dest="do_D", action="store_true",
               help="(vong 14-B) in can bang nang luong va D moi buoc tai (code/do_D.py); chi doc")
p.add_argument("--stagtol", type=float, default=None,
               help="(vong 12-I) dung sai so le CHAT HON: thoat khi max|dg| < 1e-6 VA < STAGTOL; "
                    "mac dinh tat (giu nguyen 1e-6 nhu cu)")
p.add_argument("--udeg", type=int, choices=[1, 2], default=1,
               help="bac Lagrange cua chuyen vi u (vong 12-O): 1 = Q1/P1 nhu cu (mac dinh, "
                    "khong doi tung bit); 2 = Q2/P2, d van bac 1")
p.add_argument("--omega", type=float, default=1.5,
               help="(vong 13-U) he so over-relaxation cho --bo-giai stag-omega")
p.add_argument("--bo-giai", dest="bo_giai", choices=["staggered", "monolithic", "stag-omega"], default="staggered",
               help="(vong 13-U) staggered = nhu cu (mac dinh, khong doi tung bit); monolithic = Newton dong "
                    "thoi tren (u,d), SNES vinewtonrsls voi can duoi d_n, H = max(H_n, Pi_S psi+(u)) danh gia lai "
                    "o MOI lan tinh phan du; buoc that bai -> cuu bang vong staggered (dem, in CUU)")
p.add_argument("--out", default=None)
args = p.parse_args()
if args.ghi_nguoc and (args.hspace != "cg1" or not args.do_B):
    raise SystemExit("--ghi-nguoc chi dung voi --hspace cg1 va --do-B")

L = 1.0                 # plate side, mm
E0, nu = 25000.0, 0.20  # MPa
ft = 3.5                # MPa
Gc = 0.016              # N/mm  (= 16 J/m^2)
# --E/--nu/--Gc (30/10/2026, nghien cuu H, benchmark Miehe 2010): chi doi khi
# nguoi dung dat; khong dat thi gia tri cu, nen moi lan chay cu khong doi.
if args.E is not None:
    E0 = args.E
if args.nu is not None:
    nu = args.nu
if args.Gc is not None:
    Gc = args.Gc
if args.ft is not None:   # vong 12-E: chi doi khi nguoi dung dat --ft
    ft = args.ft
ell = args.ell

# h <= ell/5 is the community rule of thumb; ell/2 is documented as too coarse
nx = args.nx if args.nx else int(np.ceil(L / (ell / 5.0)))
if nx > 400:
    if args.nx:
        # --nx do NGUOI DUNG dat thi ton trong.  Truoc day tran 400 ap ca cho
        # --nx, nen "--nx 600" bi am tham ha xuong 400.
        if MPI.COMM_WORLD.rank == 0:
            print(f"[warn] nx = {nx} (nguoi dung dat, vuot tran cu 400); "
                  f"so nut = {(nx+1)**2} -- theo doi RAM")
    else:
        nx = 400            # keep it inside 4 GB of RAM
        if MPI.COMM_WORLD.rank == 0:
            print(f"[warn] mesh capped at {nx}; h/ell = {L/nx/ell:.2f} (want <= 0.2)")

# The displacement at which an UNNOTCHED plate would first reach f_t.  The
# notch concentrates stress, so the peak arrives earlier than this -- but it
# fixes the order of magnitude, which is what a hand-picked umax gets wrong.
# ---------------------------------------------------- the loading schedule
# The first campaign anchored umax on the elastic limit and loaded to 2e-3 mm.
# That was the wrong scale.  Full separation of a cohesive crack needs the
# COHESIVE OPENING
#         w_c = 2 Gc / ft = 0.00914 mm,
# which is 65 times the elastic limit, so the run stopped at roughly a fifth
# of the way and every reported peak was a wobble on a plateau: d_tip never
# passed 0.10 and the load ended at 92-97 % of its maximum.
#
# Two stages, because one uniform ramp to 3 w_c leaves two or three steps
# below the peak: a fine stage that resolves the peak, then a coarse stage
# that carries the crack across the ligament.
u_elastic = ft * L / E0
w_c = 2.0 * Gc / ft
if args.umax <= 0.0:
    args.umax = 3.0 * w_c
if args.u1 <= 0.0:
    args.u1 = 4.0 * u_elastic

comm = MPI.COMM_WORLD
n2 = max(1, args.steps - args.n1)
_ramp = np.concatenate([
    np.linspace(0.0, args.u1, args.n1 + 1)[1:],
    np.linspace(args.u1, args.umax, n2 + 1)[1:]])
_chu_ky = None
if args.duong_tai:                                     # vong 13-S: duong tai chu ky
    _ua, _ub, _nc = args.duong_tai.split(",")
    _ub, _nc = float(_ub), int(_nc)
    _ia = int(np.argmin(np.abs(_ramp - float(_ua))))
    _ramp = np.concatenate([_ramp[:_ia + 1], np.linspace(_ramp[_ia], _ub, _nc + 1)[1:],
                            np.linspace(_ub, _ramp[_ia], _nc + 1)[1:], _ramp[_ia + 1:]])
    _chu_ky = (_ia + 2, _ia + 1 + 2 * _nc)            # cac buoc (1-based) do + tai lai
    args.steps = len(_ramp)
    if comm.rank == 0:
        print(f"  DUONG TAI CHU KY: u_A = {_ramp[_ia]:.6e} (buoc {_ia + 1}), do ve {_ub:.3e} trong {_nc} buoc, "
              f"tai lai trong {_nc} buoc (buoc {_chu_ky[0]}-{_chu_ky[1]}); tong {args.steps} buoc", flush=True)
if comm.rank == 0:
    print(f"  w_c = 2Gc/ft = {w_c:.5f} mm ; elastic limit = {u_elastic:.3e} mm "
          f"({w_c/u_elastic:.0f}x smaller)")
    print(f"  ramp: {args.n1} fine steps to {args.u1:.3e} "
          f"(step {args.u1/args.n1:.2e}), then {n2} steps to {args.umax:.3e} "
          f"(step {(args.umax-args.u1)/n2:.2e})")
if comm.rank == 0:
    print(f"model={args.model}  ell={ell} mm  nx={nx}  h={L/nx:.4f} mm  "
          f"h/ell={L/nx/ell:.2f}")

# --cell tri: cung hinh vuong, cung nx, nhung moi o vuong chia thanh BON tam
# giac boi hai duong cheo ("crossed"; DOLFINx them mot nut o tam moi o).  Chon
# crossed vi do la kieu duy nhat ma luoi bat bien qua phep doi xung guong
# y -> 1 - y cua SENT (va ca x -> 1 - x): "right" va "left" anh xa vao nhau
# qua phep doi xung do, nen moi duong cheo co huong san la mot do lech co san
# cua LUOI, chinh no co the be cong vet nut DG0 ma ta can lam doi chung thang.
# Luoi crossed van giu cac canh ngang tren y = 0.5, nen vet khia sac (hang nut
# y = 0.5) va duong nut thang giu nguyen nhu luoi tu giac.  h van la canh O
# VUONG, L/nx: nut tam o (i + 1/2, j + 1/2) h nen tieu chi |y - 0.5| < 0.4 h
# cua vet khia khong bat nut tam nao (51 nut o nx = 100, nhu Q1).
# --phanhoach (vong 9-S, 13/11/2026): doi PHAN HOACH ma khong doi luoi.  Khac
# mac-dinh thi dung CUNG luoi Q1 nx x nx tren [0,1]^2 bang create_mesh: nut
# (i, j) -> chi so j*(nx+1)+i, toa do (i/nx, j/nx); o (i, j) -> [v(i,j), v(i+1,j),
# v(i,j+1), v(i+1,j+1)].  Nhan 0 giu toan bo luoi dau vao.  do-thi: bo phan
# hoach do thi mac dinh cua DOLFINx, ghost lop mat (nhu create_unit_square).
# dai-x / dai-y: o (i, j) ve nhan floor(i*n/nx) / floor(j*n/nx), cong them
# ghost cho moi nhan so huu mot o chung MAT (ke trai/phai/duoi/tren) = ghost lop
# mat.  --xao S: hoan vi thu tu o dau vao (thu tu danh so ban dau).
_PH_PART = None
def _ph_partitioner(owner, ij):
    """Ham phan hoach o cho create_mesh: dich = [chu] + cac nhan so huu o ke mat."""
    from dolfinx import graph as _graph
    def _part(_comm, n, *rest):
        cells = rest[-1]
        if isinstance(cells, (list, tuple)):
            cells = cells[0]
        nloc = np.asarray(cells).size // 4
        def _al(dat, off):
            # create_mesh (C++) can AdjacencyList_int32 goc, khong phai lop boc Python.
            a = _graph.adjacencylist(np.asarray(dat, dtype=np.int32),
                                     np.asarray(off, dtype=np.int32))
            return getattr(a, "_cpp_object", a)
        if nloc == 0:
            return _al(np.zeros(0), np.zeros(1))
        if nloc != len(owner):
            raise SystemExit(f"--phanhoach: nhan {comm.rank} co {nloc} o, mong {len(owner)}")
        own2 = np.full((nx + 2, nx + 2), -1, dtype=np.int64)
        own2[ij[:, 0] + 1, ij[:, 1] + 1] = owner
        data, offs = [], [0]
        for c in range(nloc):
            i, j = ij[c, 0] + 1, ij[c, 1] + 1
            r = int(owner[c]); dst = [r]
            for q in (own2[i - 1, j], own2[i + 1, j], own2[i, j - 1], own2[i, j + 1]):
                if q >= 0 and q != r and q not in dst:
                    dst.append(int(q))
            data.extend(dst); offs.append(len(data))
        return _al(data, offs)
    return _part


def _ph_build():
    import basix.ufl as _bu
    if args.cell != "quad" or args.pores:
        raise SystemExit("--phanhoach khac mac-dinh chi ho tro --cell quad, khong --pores")
    if comm.rank == 0:
        I, J = np.meshgrid(np.arange(nx + 1), np.arange(nx + 1))
        X = np.stack([I.ravel() / nx, J.ravel() / nx], axis=1).astype(np.float64)
        ci, cj = np.meshgrid(np.arange(nx), np.arange(nx))
        ci, cj = ci.ravel(), cj.ravel()
        v = lambda i, j: j * (nx + 1) + i
        cells = np.stack([v(ci, cj), v(ci + 1, cj), v(ci, cj + 1), v(ci + 1, cj + 1)],
                         axis=1).astype(np.int64)
        if args.xao:
            pm = np.random.default_rng(args.xao).permutation(len(cells))
            cells, ci, cj = cells[pm], ci[pm], cj[pm]
        ij = np.stack([ci, cj], axis=1)
    else:
        X = np.zeros((0, 2), dtype=np.float64)
        cells = np.zeros((0, 4), dtype=np.int64)
        ij = np.zeros((0, 2), dtype=np.int64)
    e = _bu.element("Lagrange", "quadrilateral", 1, shape=(2,))
    if args.phanhoach == "do-thi":
        # DOLFINx 0.11: create_cell_partitioner(mode, max_facet_to_cell_links); 2 = luoi
        # da tap khong re nhanh, nhu create_unit_square dung.
        part = mesh.create_cell_partitioner(mesh.GhostMode.shared_facet, 2)
    else:
        k = 0 if args.phanhoach == "dai-x" else 1
        owner = np.minimum((ij[:, k] * comm.size) // nx, comm.size - 1).astype(np.int64)
        part = _ph_partitioner(owner, ij)
    prm = list(_inspect.signature(mesh.create_mesh).parameters)
    kw = {"comm": comm, "cells": cells, "x": X, "partitioner": part}
    kw[[q for q in prm if q in ("e", "domain", "coordinate_element", "element")][0]] = e
    return mesh.create_mesh(**kw)


# --notch geom (vong 11-A, 17/11/2026): khe ho HINH HOC that thay cho hang nut d = 1.
# Cung luoi Q1 nx x nx tren [0,1]^2 (dung create_mesh nhu _ph_build), nhung moi
# nut (i, nx/2) voi i < nx/2 (y = 0.5, x < 0.5; ca nut canh trai) duoc NHAN DOI:
# o phia duoi (cj = nx/2 - 1) giu nut goc, o phia tren (cj = nx/2) dung ban sao.
# Nut mui khia (nx/2, nx/2) dung chung.  Ban sao dat o y = 0.5 + _GEOM_EPS de toa
# do bac tu do khong trung nhau (diem kiem anh xa lai theo toa do); _GEOM_EPS =
# 1e-8 mm << h.  Hai mat khe tu do (khong dieu kien bien), khong dat d = 1.
# Mac dinh (hang-nut) khong cham vao nhanh nay: ket qua cu giu nguyen tung bit.
_GEOM_EPS = 1.0e-8


def _geom_build():
    import basix.ufl as _bu
    if args.refine_box:
        return _geom_hop_build()
    if args.refine_tip > 0.0:
        return _geom_tinh_build()
    if args.cell != "quad" or args.pores or args.phanhoach != "mac-dinh":
        raise SystemExit("--notch geom chi ho tro --cell quad, khong --pores/--phanhoach")
    # Vong 12-L (10/12/2026): --jitter voi khe hinh hoc chi cho khi --sharpnotch.  _jitter_mesh giu
    # co dinh nut bien va nut y = 0.5, x <= 0.5 (|yg - 0.5| < 0.4h & xg < 0.5 + 0.4h): ca hai ban sao
    # nut khe (cung chi so luoi i, j nen cung khoa bam) va nut mui khia; nut y = 0.5, x > 0.5 bi dich.
    if args.jitter > 0.0 and not args.sharpnotch:
        raise SystemExit("--notch geom --jitter can --sharpnotch")
    if nx % 2:
        raise SystemExit("--notch geom can nx chan")
    m = nx // 2
    if comm.rank == 0:
        I, J = np.meshgrid(np.arange(nx + 1), np.arange(nx + 1))
        X = np.stack([I.ravel() / nx, J.ravel() / nx], axis=1).astype(np.float64)
        Xd = np.stack([np.arange(m) / nx, np.full(m, 0.5 + _GEOM_EPS)], axis=1)
        X = np.concatenate([X, Xd]).astype(np.float64)
        nv0 = (nx + 1) ** 2
        ci, cj = np.meshgrid(np.arange(nx), np.arange(nx))
        ci, cj = ci.ravel(), cj.ravel()
        v = lambda i, j: j * (nx + 1) + i
        def vt(i, j):          # nut duoi cua o phia tren khe: dung ban sao
            return np.where((j == m) & (cj == m) & (i < m), nv0 + np.minimum(i, m - 1), v(i, j))
        cells = np.stack([vt(ci, cj), vt(ci + 1, cj), v(ci, cj + 1), v(ci + 1, cj + 1)],
                         axis=1).astype(np.int64)
    else:
        X = np.zeros((0, 2), dtype=np.float64)
        cells = np.zeros((0, 4), dtype=np.int64)
    e = _bu.element("Lagrange", "quadrilateral", 1, shape=(2,))
    part = mesh.create_cell_partitioner(mesh.GhostMode.shared_facet, 2)
    prm = list(_inspect.signature(mesh.create_mesh).parameters)
    kw = {"comm": comm, "cells": cells, "x": X, "partitioner": part}
    kw[[q for q in prm if q in ("e", "domain", "coordinate_element", "element")][0]] = e
    if comm.rank == 0:
        print(f"  KHIA: --notch geom  khe hinh hoc, {m} nut nhan doi tren y = 0.5, x < 0.5 "
              f"(ban sao y + {_GEOM_EPS:g}); khong dat d = 1", flush=True)
    return mesh.create_mesh(**kw)


# --refine-tip R --refine-levels k (vong 12-A, 10/12/2026): khe hinh hoc tren luoi Q1 TICH TENXO
# phan cap thay cho luoi deu.  Moi phuong dung cung mot day toa do g (doi xung quanh 0.5, chua 0.5):
# buoc hf = (1/nx)/2^k trong |s - 0.5| <= R (R lam tron ve boi so 1/nx), roi cac dai chuyen tiep
# (moi dai rong refine_band o tho, buoc gap doi moi cap), roi buoc 1/nx toi bien.  Moi toa do la
# so nguyen q chia U = nx*2^k, nen k = 0 cho dung I/nx (tai lap luoi deu tung bit) va mot o tho
# 1/nx bat ky trung bien voi luoi deu.  Nhan doi nut khe, thu tu nut/o: y het _geom_build (nx -> N).
def _tinh_toa_do():
    k, b = args.refine_levels, args.refine_band
    if k < 0 or b < 1:
        raise SystemExit("--refine-levels >= 0, --refine-band >= 1")
    s = 2 ** k
    U = nx * s
    c = U // 2
    r0 = int(round(args.refine_tip * nx)) * s
    q = list(range(c, min(c + r0, U) + 1))
    for j in range(k - 1, 0, -1):
        st = 2 ** (k - j)
        for _ in range(b * 2 ** j):
            if q[-1] + st <= U:
                q.append(q[-1] + st)
    while q[-1] + s <= U:
        q.append(q[-1] + s)
    if q[-1] != U:
        raise SystemExit("--refine-tip: day toa do khong khop bien")
    qr = np.array(q, dtype=np.int64)
    qa = np.concatenate([U - qr[::-1][:-1], qr])
    return qa / U, U


def _geom_tinh_build():
    import basix.ufl as _bu
    if (args.cell != "quad" or args.pores or args.jitter > 0.0 or args.phanhoach != "mac-dinh"
            or args.do_B or args.hspace in ("cg1nmax_xtip", "dg1nut")):
        raise SystemExit("--refine-tip chi ho tro --notch geom --cell quad, khong --pores/--jitter/"
                         "--phanhoach/--do-B/cg1nmax_xtip/dg1nut")
    if nx % 2:
        raise SystemExit("--notch geom can nx chan")
    g, U = _tinh_toa_do()
    N = len(g) - 1
    m = N // 2
    if comm.rank == 0:
        I, J = np.meshgrid(np.arange(N + 1), np.arange(N + 1))
        X = np.stack([g[I.ravel()], g[J.ravel()]], axis=1).astype(np.float64)
        Xd = np.stack([g[:m], np.full(m, 0.5 + _GEOM_EPS)], axis=1)
        X = np.concatenate([X, Xd]).astype(np.float64)
        nv0 = (N + 1) ** 2
        ci, cj = np.meshgrid(np.arange(N), np.arange(N))
        ci, cj = ci.ravel(), cj.ravel()
        v = lambda i, j: j * (N + 1) + i
        def vt(i, j):          # nut duoi cua o phia tren khe: dung ban sao
            return np.where((j == m) & (cj == m) & (i < m), nv0 + np.minimum(i, m - 1), v(i, j))
        cells = np.stack([vt(ci, cj), vt(ci + 1, cj), v(ci, cj + 1), v(ci + 1, cj + 1)],
                         axis=1).astype(np.int64)
    else:
        X = np.zeros((0, 2), dtype=np.float64)
        cells = np.zeros((0, 4), dtype=np.int64)
    e = _bu.element("Lagrange", "quadrilateral", 1, shape=(2,))
    part = mesh.create_cell_partitioner(mesh.GhostMode.shared_facet, 2)
    prm = list(_inspect.signature(mesh.create_mesh).parameters)
    kw = {"comm": comm, "cells": cells, "x": X, "partitioner": part}
    kw[[q for q in prm if q in ("e", "domain", "coordinate_element", "element")][0]] = e
    if comm.rank == 0:
        dg = np.diff(g)
        print(f"  KHIA: --notch geom  khe hinh hoc, {m} nut nhan doi tren y = 0.5, x < 0.5 "
              f"(ban sao y + {_GEOM_EPS:g}); khong dat d = 1", flush=True)
        print(f"  TINH CUC BO: --refine-tip {args.refine_tip:g} --refine-levels {args.refine_levels} "
              f"--refine-band {args.refine_band}  N = {N} o/phuong  h mui khe = {dg[m]:.6e} "
              f"(1/{1.0/dg[m]:.0f})  h tho = {dg.max():.6e}  vung min |s-0.5| <= "
              f"{int(round(args.refine_tip * nx)) / nx:g}", flush=True)
    return mesh.create_mesh(**kw)


# --refine-box X0,X1,HY (vong 14-B, 22/12/2026): nhu --refine-tip nhung vung min la hop doc CA
# duong nut; hai phuong co day toa do rieng.  Cung cach nhan doi nut khe, thu tu nut/o.
def _hop_toa_do(lo, hi):
    k, b = args.refine_levels, args.refine_band
    s = 2 ** k
    U = nx * s
    lo = int(round(lo * nx)) * s
    hi = int(round(hi * nx)) * s
    def _ngoai(a):                      # cac toa do tu a di len toi U
        q = [a]
        for j in range(k - 1, 0, -1):
            for _ in range(b * 2 ** j):
                q.append(q[-1] + 2 ** (k - j))
        while q[-1] + s <= U:
            q.append(q[-1] + s)
        if q[-1] != U:
            raise SystemExit("--refine-box: day toa do khong khop bien")
        return q[1:]
    tren = _ngoai(hi)
    duoi = [U - v for v in _ngoai(U - lo)][::-1]
    return np.array(duoi + list(range(lo, hi + 1)) + tren, dtype=np.int64) / U


def _geom_hop_build():
    import basix.ufl as _bu
    if (args.cell != "quad" or args.pores or args.jitter > 0.0 or args.phanhoach != "mac-dinh"
            or args.do_B or args.hspace in ("cg1nmax_xtip", "dg1nut")
            or args.refine_tip > 0.0 or args.refine_levels < 1 or nx % 2):
        raise SystemExit("--refine-box can --notch geom --cell quad, nx chan, --refine-levels >= 1")
    x0, x1, hy = (float(v) for v in args.refine_box.split(","))
    gx, gy = _hop_toa_do(x0, x1), _hop_toa_do(0.5 - hy, 0.5 + hy)
    Nx, Ny = len(gx) - 1, len(gy) - 1
    m = int(np.searchsorted(gx, 0.5))
    jm = int(np.searchsorted(gy, 0.5))
    if gx[m] != 0.5 or gy[jm] != 0.5:
        raise SystemExit("--refine-box: 0.5 khong nam tren day toa do")
    if comm.rank == 0:
        I, J = np.meshgrid(np.arange(Nx + 1), np.arange(Ny + 1))
        X = np.stack([gx[I.ravel()], gy[J.ravel()]], axis=1).astype(np.float64)
        Xd = np.stack([gx[:m], np.full(m, 0.5 + _GEOM_EPS)], axis=1)
        X = np.concatenate([X, Xd]).astype(np.float64)
        nv0 = (Nx + 1) * (Ny + 1)
        ci, cj = np.meshgrid(np.arange(Nx), np.arange(Ny))
        ci, cj = ci.ravel(), cj.ravel()
        v = lambda i, j: j * (Nx + 1) + i
        def vt(i, j):
            return np.where((j == jm) & (cj == jm) & (i < m), nv0 + np.minimum(i, m - 1), v(i, j))
        cells = np.stack([vt(ci, cj), vt(ci + 1, cj), v(ci, cj + 1), v(ci + 1, cj + 1)],
                         axis=1).astype(np.int64)
    else:
        X = np.zeros((0, 2), dtype=np.float64)
        cells = np.zeros((0, 4), dtype=np.int64)
    e = _bu.element("Lagrange", "quadrilateral", 1, shape=(2,))
    part = mesh.create_cell_partitioner(mesh.GhostMode.shared_facet, 2)
    prm = list(_inspect.signature(mesh.create_mesh).parameters)
    kw = {"comm": comm, "cells": cells, "x": X, "partitioner": part}
    kw[[q for q in prm if q in ("e", "domain", "coordinate_element", "element")][0]] = e
    if comm.rank == 0:
        print(f"  KHIA: --notch geom  khe hinh hoc, {m} nut nhan doi tren y = 0.5, x < 0.5; "
              f"khong dat d = 1", flush=True)
        print(f"  HOP MIN: --refine-box {args.refine_box} --refine-levels {args.refine_levels}  "
              f"Nx = {Nx}  Ny = {Ny}  h min = {np.diff(gy).min():.6e}  "
              f"h tho = {np.diff(gy).max():.6e}", flush=True)
    return mesh.create_mesh(**kw)


# --notch geom --cell tri (vong 12-D, 10/12/2026): cung khe hinh hoc nhu _geom_build
# (nut (i, nx/2), i < nx/2 nhan doi, ban sao y + _GEOM_EPS cho o phia tren, mui khia
# dung chung), nhung moi o vuong chia BON tam giac crossed voi nut tam o
# ((i + 1/2)/nx, (j + 1/2)/nx) nhu create_unit_square(..., crossed).  Nut tam khong
# nam tren y = 0.5 nen khong nhan doi.  Nhanh moi; duong tu giac khong doi.
def _geom_build_tri():
    import basix.ufl as _bu
    if args.pores or args.jitter > 0.0 or args.phanhoach != "mac-dinh":
        raise SystemExit("--notch geom --cell tri khong ho tro --pores/--jitter/--phanhoach")
    if args.refine_tip > 0.0:
        raise SystemExit("--refine-tip chua ho tro --cell tri")
    if nx % 2:
        raise SystemExit("--notch geom can nx chan")
    m = nx // 2
    if comm.rank == 0:
        I, J = np.meshgrid(np.arange(nx + 1), np.arange(nx + 1))
        X = np.stack([I.ravel() / nx, J.ravel() / nx], axis=1).astype(np.float64)
        Xd = np.stack([np.arange(m) / nx, np.full(m, 0.5 + _GEOM_EPS)], axis=1)
        nv0 = (nx + 1) ** 2
        ci, cj = np.meshgrid(np.arange(nx), np.arange(nx))
        ci, cj = ci.ravel(), cj.ravel()
        Xc = np.stack([(ci + 0.5) / nx, (cj + 0.5) / nx], axis=1)
        X = np.concatenate([X, Xd, Xc]).astype(np.float64)
        v = lambda i, j: j * (nx + 1) + i
        def vt(i, j):          # nut duoi cua o phia tren khe: dung ban sao
            return np.where((j == m) & (cj == m) & (i < m), nv0 + np.minimum(i, m - 1), v(i, j))
        c = nv0 + m + cj * nx + ci
        a, b = vt(ci, cj), vt(ci + 1, cj)
        e2, f2 = v(ci + 1, cj + 1), v(ci, cj + 1)
        cells = np.concatenate([np.stack([a, b, c], axis=1), np.stack([b, e2, c], axis=1),
                                np.stack([e2, f2, c], axis=1), np.stack([f2, a, c], axis=1)]
                               ).astype(np.int64)
    else:
        X = np.zeros((0, 2), dtype=np.float64)
        cells = np.zeros((0, 3), dtype=np.int64)
    e = _bu.element("Lagrange", "triangle", 1, shape=(2,))
    part = mesh.create_cell_partitioner(mesh.GhostMode.shared_facet, 2)
    prm = list(_inspect.signature(mesh.create_mesh).parameters)
    kw = {"comm": comm, "cells": cells, "x": X, "partitioner": part}
    kw[[q for q in prm if q in ("e", "domain", "coordinate_element", "element")][0]] = e
    if comm.rank == 0:
        print(f"  KHIA: --notch geom --cell tri  khe hinh hoc, {m} nut nhan doi tren y = 0.5, "
              f"x < 0.5 (ban sao y + {_GEOM_EPS:g}); tam giac crossed; khong dat d = 1", flush=True)
    return mesh.create_mesh(**kw)


# --notch round (vong 12-B, 10/12/2026): khia chu U KHONG ky di.  Mien bi khoet
# N = {x < 0.5 - rho, |y - 0.5| < rho} hop dia tam (0.5 - rho, 0.5) ban kinh rho
# (dinh day khia tai (0.5, 0.5), nhu mui khe hinh hoc).  Cung luoi Q1 nx x nx: bo moi o
# co nut nam han trong N; lap: bo them o co >= 3 nut tren bien khia (tranh o suy bien);
# cac nut bien khia chieu len bien N (doan thang: y = 0.5 +- rho; cung tron: chieu
# theo ban kinh).  rho phai la boi so cua h de hai mat thang trung duong luoi.
# Khong dat d = 1.  Mac dinh (hang-nut) va geom khong cham vao nhanh nay.
def _round_build():
    import basix.ufl as _bu
    if args.cell != "quad" or args.pores or args.jitter > 0.0 or args.phanhoach != "mac-dinh":
        raise SystemExit("--notch round chi ho tro --cell quad, khong --pores/--jitter/--phanhoach")
    rho = float(args.rho)
    if rho <= 0.0 or abs(rho * nx - round(rho * nx)) > 1e-9 or round(rho * nx) < 2:
        raise SystemExit("--notch round can rho = k*h, k >= 2")
    cx, cy, tol = 0.5 - rho, 0.5, 1e-9
    if comm.rank == 0:
        I, J = np.meshgrid(np.arange(nx + 1), np.arange(nx + 1))
        X = np.stack([I.ravel() / nx, J.ravel() / nx], axis=1).astype(np.float64)
        ci, cj = np.meshgrid(np.arange(nx), np.arange(nx))
        ci, cj = ci.ravel(), cj.ravel()
        v = lambda i, j: j * (nx + 1) + i
        cells = np.stack([v(ci, cj), v(ci + 1, cj), v(ci, cj + 1), v(ci + 1, cj + 1)], axis=1)
        nin = (((X[:, 0] < cx - tol) & (np.abs(X[:, 1] - cy) < rho - tol))
               | ((X[:, 0] - cx) ** 2 + (X[:, 1] - cy) ** 2 < (rho - tol) ** 2))
        rm = nin[cells].any(axis=1)
        for _ in range(50):
            bn = np.zeros(len(X), dtype=bool)
            bn[np.unique(cells[rm])] = True
            bad = (~rm) & (bn[cells].sum(axis=1) >= 3)
            if not bad.any():
                break
            rm |= bad
        kept = cells[~rm]
        bnd = np.intersect1d(np.unique(kept), np.unique(cells[rm]))
        P = X[bnd].copy()
        fl = P[:, 0] <= cx + 1e-12
        P[fl, 1] = cy + np.sign(P[fl, 1] - cy) * rho
        r = X[bnd][~fl] - np.array([cx, cy])
        P[~fl] = np.array([cx, cy]) + rho * r / np.linalg.norm(r, axis=1)[:, None]
        X[bnd] = P
        used = np.unique(kept)
        mp = -np.ones(len(X), dtype=np.int64)
        mp[used] = np.arange(len(used))
        X = np.ascontiguousarray(X[used], dtype=np.float64)
        cells = mp[kept].astype(np.int64)
        Q = X[cells]
        jmin = min(float(np.min((Q[:, b, 0] - Q[:, a, 0]) * (Q[:, c, 1] - Q[:, a, 1])
                                - (Q[:, b, 1] - Q[:, a, 1]) * (Q[:, c, 0] - Q[:, a, 0])))
                   for a, b, c in ((0, 1, 2), (1, 3, 0), (3, 2, 1), (2, 0, 3)))
        print(f"  KHIA: --notch round  rho = {rho:g} mm ({round(rho * nx)} h), {int(rm.sum())} o bi bo, "
              f"{len(bnd)} nut bien khia, {len(cells)} o; det goc nho nhat / h^2 = {jmin * nx * nx:.4f}; "
              f"khong dat d = 1", flush=True)
        if jmin <= 0.0:
            raise SystemExit("--notch round: o suy bien")
    else:
        X = np.zeros((0, 2), dtype=np.float64)
        cells = np.zeros((0, 4), dtype=np.int64)
    e = _bu.element("Lagrange", "quadrilateral", 1, shape=(2,))
    part = mesh.create_cell_partitioner(mesh.GhostMode.shared_facet, 2)
    prm = list(_inspect.signature(mesh.create_mesh).parameters)
    kw = {"comm": comm, "cells": cells, "x": X, "partitioner": part}
    kw[[q for q in prm if q in ("e", "domain", "coordinate_element", "element")][0]] = e
    return mesh.create_mesh(**kw)


if args.notch == "round":
    domain = _round_build()
elif args.notch == "geom" and args.cell == "tri":
    domain = _geom_build_tri()
elif args.notch == "geom":
    domain = _geom_build()
elif args.phanhoach != "mac-dinh":
    domain = _ph_build()
elif args.cell == "tri":
    domain = mesh.create_unit_square(comm, nx, nx, mesh.CellType.triangle,
                                     diagonal=mesh.DiagonalType.crossed)
else:
    domain = mesh.create_unit_square(comm, nx, nx, mesh.CellType.quadrilateral)


def _ph_van_tay():
    """In van tay phan hoach: so o so huu moi nhan, so o ghost, CRC32 cua mang chu
    so huu theo o (i, j) (tinh tu tam o).  Chi doc, khong doi gi."""
    import zlib
    tdim = domain.topology.dim
    _im = domain.topology.index_map(tdim)
    nloc, ngh = _im.size_local, _im.num_ghosts
    try:
        mid = mesh.compute_midpoints(domain, tdim, np.arange(nloc, dtype=np.int32))
    except Exception:                                      # pragma: no cover
        mid = np.zeros((0, 3))
    hh = L / nx
    ii = np.clip(np.floor(mid[:, 0] / hh), 0, nx - 1).astype(np.int64)
    jj = np.clip(np.floor(mid[:, 1] / hh), 0, nx - 1).astype(np.int64)
    allk = comm.gather(jj * nx + ii, root=0)
    cnt = comm.gather((nloc, ngh), root=0)
    if comm.rank == 0:
        own = np.full(nx * nx, -1, dtype=np.int32)
        for r, kk in enumerate(allk):
            own[kk] = r
        o2 = own.reshape(nx, nx)                   # [j, i]
        cat = int(np.sum(o2[nx // 2 - 1, :] != o2[nx // 2, :]))   # cap o ke qua y = 0.5 khac nhan
        print(f"  PHAN HOACH: --phanhoach {args.phanhoach} --xao {args.xao}  nhan = {comm.size}  "
              f"o so huu/ghost = {[c[0] for c in cnt]}/{[c[1] for c in cnt]}  "
              f"thieu = {int((own < 0).sum())}  crc = {zlib.crc32(own.tobytes()):08x}  "
              f"cot qua y=0.5 khac nhan = {cat}/{nx}", flush=True)


_ph_van_tay()
if comm.rank == 0:
    _nc = domain.topology.index_map(domain.topology.dim).size_global
    _nv = domain.topology.index_map(0).size_global
    print(f"  LUOI: --cell {args.cell}"
          + ("  (tam giac P1, crossed)" if args.cell == "tri" else "  (tu giac Q1)")
          + f"  so phan tu = {_nc}  so dinh = {_nv}", flush=True)


# ------------------------------------------------------------- nhieu luoi
# --jitter FRAC --seed S: dich moi nut TRONG mot khoang gia ngau nhien toi da
# FRAC*h theo x va theo y.  Do dich tinh tu CHI SO LUOI (i, j) = round(x/h,
# y/h) cua toa do GOC va hat giong, qua ham bam splitmix64, nen nut nao cung
# nhan dung mot do dich du no nam o nhan nao, la nut so huu hay ghost: nhieu
# khong phu thuoc phan hoach.  Khong dich: nut bien (bon canh) va nut tren
# vet khia (khia sac: hang nut y = 0.5, x <= 0.5; khia day: ca dai notchw ke ca
# hai mat), dung tieu chi cua notch() ben duoi.  FRAC = 0 thi khong cham vao
# luoi, ket qua giu nguyen tung bit.
def _splitmix64(z):
    z = z + np.uint64(0x9E3779B97F4A7C15)
    z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    return z ^ (z >> np.uint64(31))


def _jitter_mesh(frac, seed):
    if args.pores:
        raise SystemExit("--jitter chua ho tro --pores")
    if args.cell != "quad":
        # Chi so (i, j) = round(x/h, y/h) gan nut tam o crossed vao nut goc o
        # ben canh: hai nut cung mot khoa bam.  Chua ho tro, dung han.
        raise SystemExit("--jitter chua ho tro --cell tri")
    h = L / nx
    X = domain.geometry.x
    ii = np.rint(X[:, 0] / h).astype(np.int64)
    jj = np.rint(X[:, 1] / h).astype(np.int64)
    xg, yg = ii * h, jj * h                    # toa do goc, dung tren luoi deu
    fixed = (ii <= 0) | (ii >= nx) | (jj <= 0) | (jj >= nx)
    if args.sharpnotch:
        fixed |= (np.abs(yg - 0.5) < 0.4 * h) & (xg < 0.5 + 0.4 * h)
    else:
        fixed |= ((np.abs(yg - 0.5) <= args.notchw + 0.4 * h)
                  & (xg < 0.5 + 0.4 * h))
    key = ((np.uint64(seed) << np.uint64(32))
           | (jj * (nx + 1) + ii).astype(np.uint64)) * np.uint64(2)
    _u = lambda z: (_splitmix64(z) >> np.uint64(11)).astype(np.float64) * 2.0 ** -53
    dx = (2.0 * _u(key) - 1.0) * frac * h
    dy = (2.0 * _u(key + np.uint64(1)) - 1.0) * frac * h
    dx[fixed] = 0.0
    dy[fixed] = 0.0
    X[:, 0] += dx                              # nut giu nguyen: dx = dy = 0, toa do khong doi
    X[:, 1] += dy
    # Tong kiem tren nut SO HUU: phai trung nhau o moi so nhan.
    try:
        nown = domain.geometry.index_map().size_local
    except Exception:                                      # pragma: no cover
        nown = len(X)
    s = comm.allreduce(np.array([float((~fixed[:nown]).sum()),
                                 float(dx[:nown].sum()), float(dy[:nown].sum()),
                                 float(np.abs(dx[:nown]).sum() + np.abs(dy[:nown]).sum())]),
                       op=MPI.SUM)
    mx = comm.allreduce(float(max(np.abs(dx).max(), np.abs(dy).max())) / h if len(X) else 0.0,
                        op=MPI.MAX)
    if comm.rank == 0:
        print(f"  NHIEU LUOI: so nut dich = {int(s[0])}  max|dich|/h = {mx:.4f}  "
              f"tong dx = {s[1]:.12e}  tong dy = {s[2]:.12e}  tong |dich| = {s[3]:.12e}",
              flush=True)


if comm.rank == 0:
    print(f"  NHIEU LUOI: --jitter {args.jitter:g} --seed {args.seed}"
          + ("   (tat)" if args.jitter <= 0.0 else
             "   *** LUOI BI DICH -- CA NGHIEN CUU NHIEU"), flush=True)
if args.jitter > 0.0:
    _jitter_mesh(args.jitter, args.seed)

V_u = functionspace(domain, ("Lagrange", 1, (2,)))
# --udeg 2 (vong 12-O, 10/12/2026): chuyen vi bac hai (Q2 tren tu giac), d van Q1.
# Khe hinh hoc: bac tu do giua canh suy ra tu to-po, canh mat duoi/mat tren khe noi
# cac dinh khac nhau (goc / ban sao) nen nut giua canh cung tu nhan doi.  Phan luc
# doc bang cong ao voi v = 1 tren MOI bac tu do cua canh tren (ca nut giua canh).
if args.udeg == 2:
    V_u = functionspace(domain, ("Lagrange", 2, (2,)))
    if comm.rank == 0:
        print("  CHUYEN VI: --udeg 2  (Lagrange bac 2, d bac 1)", flush=True)
    _nu_g = V_u.dofmap.index_map.size_global
    if comm.rank == 0:
        print(f"  UDEG2: so nut V_u = {_nu_g}  (khe hinh hoc ky vong (2nx+1)^2 + nx = "
              f"{(2 * nx + 1) ** 2 + nx})", flush=True)
V_d = functionspace(domain, ("Lagrange", 1))
# Truong lich su H phai HANG TRONG TUNG PHAN TU.  psi_pos(u) chua grad(u), voi u
# bac 1 thi grad(u) gian doan qua bien phan tu; noi suy no vao mot khong gian
# lien tuc thi tai moi nut dung chung "phan tu nao ghi sau thi thang", va thu tu
# o phu thuoc phan hoach -> huong vet nut phu thuoc so nhan.  DG0 khong co bac
# tu do dung chung nen khong con cho cho su tuy tien do.
# --hspace cg1 dung lai V_d lam khong gian cua H, dung nhu ma truoc ban va DG0,
# de do tat ma moi thu khac giu nguyen.
#
# Ba cach luu nua (29/10/2026, nghien cuu C "khong gian cua H"), de tach hai
# yeu to ma cg1 -> dg0 doi CUNG LUC: diem danh gia psi+ (nut -> tam phan tu) va
# viec ghi de (phan tu ghi sau thang).  Ca ba khong co nguoi ghi sau:
#   cg1l2  : moi vong so le, chieu L2 psi+ len V_d (ma tran khoi luong day du,
#            ve phai tich phan Gauss 2x2 = cung cac diem cua --hspace quad), roi
#            H = max(H, hinh chieu) tung nut.  H lien tuc, khong ghi de.
#   cg1avg : psi+ lay tai TAM phan tu (dung nhu dg0), roi trung binh ve moi nut
#            tren cac phan tu chua nut, trong so = DIEN TICH phan tu (tren luoi
#            deu bang trong so bang nhau), H = max(H, trung binh) tung nut.  Cung
#            diem danh gia voi dg0; chi khac la luu lien tuc.
#   quad   : H va psi+ tren phan tu cau phuong (basix quadrature_element) bac
#            _QDEG = 2: Gauss 2x2 tren tu giac, 3 diem tren tam giac.  So hang
#            g(d) H cua phuong trinh hu hong tich phan DUNG bang quy tac do, nen H
#            song tai diem cau phuong cua dang hu hong -- cach luu cua sach giao
#            khoa (Miehe va cs. 2010).  Khac dg0 o diem danh gia, khong ghi de.
# cg1 va dg0 giu nguyen tung lenh, nen ket qua cu khong doi tung bit.
_QDEG = 2
if args.udeg == 2:
    # u bac 2: eps co bac 1 (theo moi huong tren tu giac: bac 2), psi+ ~ eps^2 bac 4 ->
    # Gauss 3x3 (bac 4) cho --hspace quad / cg1l2; dung cho CA so hang g(d) H va H.
    _QDEG = 4
if args.hspace == "dg0":
    V_H = functionspace(domain, ("DG", 0))
elif args.hspace == "dg1nut":
    # Vong 11-F (08/12/2026): H trong DG1 (tren tu giac la DQ1): bac tu do tai
    # cac nut cua TUNG phan tu, khong dung chung.  psi+ danh gia tai nut cua tung
    # phan tu (diem noi suy cua V_H, nhanh mac dinh psi_fn.interpolate), H = max
    # diem-diem; so hang g(d) H dung ufl.dx mac dinh: uoc luong bac cua UFL
    # (g'(d) H q: 1+1+1 = 3 theo moi huong) la dung bac, tich phan chinh xac.
    V_H = functionspace(domain, ("DG", 1))
elif args.hspace == "quad":
    import basix, basix.ufl
    V_H = functionspace(domain, basix.ufl.quadrature_element(
        domain.topology.cell_name(), value_shape=(), degree=_QDEG))
    # Diem cau phuong cua phan tu tham chieu: cung quy tac mac dinh ma
    # quadrature_element va ufl.dx(quadrature_degree=_QDEG) dung.
    _QPTS = basix.make_quadrature(basix.CellType[domain.topology.cell_name()], _QDEG)[0]
else:
    V_H = V_d
_HSPACE_NOTE = {"dg0": "", "cg1": "   *** BAN TRUOC KHI SUA -- CHI DE DO TAT",
                "cg1l2": "   (chieu L2 psi+ len V_d, Gauss 2x2, H = max tung nut)",
                "cg1avg": "   (psi+ tam phan tu, trung binh ve nut theo dien tich)",
                "quad": f"   (H tai diem cau phuong, bac {_QDEG})",
                "cg1nmax": "   (psi+ tai nut cua TUNG phan tu ke, max qua phan tu, H = max tung nut)",
                "cg1nmean": "   (psi+ tai nut cua TUNG phan tu ke, trung binh qua phan tu, H = max tung nut)",
                "dg1nut": "   (H trong DG1/DQ1, psi+ tai nut cua TUNG phan tu, KHONG chia se, H = max diem-diem)",
                "cg1nmax_xtip": "   (nhu cg1nmax, nhung nut trong ban kinh 2h quanh mui khia (0.5, 0.5): "
                                "TB psi+ tam cac phan tu ke)"}
if comm.rank == 0:
    print(f"  KHONG GIAN H: --hspace {args.hspace}" + _HSPACE_NOTE[args.hspace],
          flush=True)


def _H_xyz():
    """Toa do bac tu do cua V_H.  Phan tu cau phuong khong co toa do bac tu do
    trong DOLFINx, nen voi quad tinh toa do vat ly cua tung diem cau phuong qua
    phep anh xa hinh hoc, xep theo dofmap (cuc bo, ca ghost)."""
    if args.hspace == "dg1nut":
        # Nut dung chung cho 4 bac tu do trung toa do -> _ck_remap khong anh xa duoc khi
        # doi may; day moi bac tu do 1/4 ve tam phan tu cua no de toa do thanh duy nhat.
        _c = V_H.tabulate_dof_coordinates(); _dm = V_H.dofmap.list
        _x = _c.copy(); _x[_dm] = _c[_dm] + 0.25 * (_c[_dm].mean(axis=1, keepdims=True) - _c[_dm])
        return _x
    if args.hspace != "quad":
        return V_H.tabulate_dof_coordinates()
    _pts = _QPTS
    _tm = domain.topology.index_map(domain.topology.dim)
    _nc = _tm.size_local + _tm.num_ghosts
    _ex = fem.Expression(ufl.SpatialCoordinate(domain), _pts)
    _v = np.asarray(_ex.eval(domain, np.arange(_nc, dtype=np.int32))).reshape(_nc, -1, 2)
    _dl = np.asarray(V_H.dofmap.list)[:_nc]
    _out = np.zeros((len(H.x.array), 3))
    _out[_dl.ravel(), :2] = _v.reshape(-1, 2)
    return _out

u = Function(V_u, name="u")
d = Function(V_d, name="damage")
d_old = Function(V_d)
H = Function(V_H, name="history")

# Plane strain is the physical choice for a plate; plane stress is the right
# choice for a slender bar, where it also makes the 1D modulus exactly E0 and
# the predicted peak exactly f_t.
mu = E0 / (2 * (1 + nu))
if getattr(args, "plane", "strain") == "stress":
    lam = E0 * nu / (1.0 - nu ** 2)
else:
    lam = E0 * nu / ((1 + nu) * (1 - 2 * nu))
K2 = lam + mu          # 2D bulk modulus: K = lambda + 2 mu / d with d = 2


def eps(v):
    return ufl.sym(ufl.grad(v))


def sigma0(v):
    return 2.0 * mu * eps(v) + lam * ufl.tr(eps(v)) * ufl.Identity(2)


def psi_pos(v):
    """Amor volumetric-deviatoric split, tension-positive.

    The coefficient on the volumetric term is the BULK modulus K = lambda + mu
    (two dimensions), not lambda.  Writing lambda there, as the first version
    did, silently drops mu * tr(eps)^2 / 2 from the driving energy.  On a
    uniaxial bar in plane strain that leaves psi_pos at 0.7750 of the true
    strain energy, so damage starts late and the peak stress comes out 15.9 %
    above f_t.  The A0 bar measured 4.0176 MPa against f_t = 3.5, and the
    uncorrected prediction for that run is 4.0577 MPa, which is how the error
    was identified.

    With K correct, psi_pos equals the full strain energy whenever tr(eps) > 0,
    which is what makes the identity H_crit = f_t^2 / (2 E) hold.
    """
    e = eps(v)
    tr_p = 0.5 * (ufl.tr(e) + abs(ufl.tr(e)))
    e_dev = e - ufl.tr(e) / 2.0 * ufl.Identity(2)
    if args.split == "spectral":
        # Phan tich pho (Miehe, Hofacker, Welschinger 2010):
        #   psi+ = 0.5 lam <tr eps>+^2 + mu sum_i <eps_i>+^2
        # Tri rieng 2x2 dang dong kin.  +1e-30 trong sqrt de kha vi tai eps = 0.
        _q = ufl.sqrt(((e[0, 0] - e[1, 1]) / 2.0) ** 2 + e[0, 1] ** 2 + 1.0e-30)
        _e1 = ufl.tr(e) / 2.0 + _q
        _e2 = ufl.tr(e) / 2.0 - _q
        _p1 = 0.5 * (_e1 + abs(_e1))
        _p2 = 0.5 * (_e2 + abs(_e2))
        return 0.5 * lam * tr_p ** 2 + mu * (_p1 ** 2 + _p2 ** 2)
    if args.split == "amor3d":
        # Vong 12-P: Amor nhat quan 3D bien dang phang (eps_zz = 0):
        #   K3 = lam + 2 mu / 3, lech 3D: |dev3|^2 = |e|^2 - tr(e)^2 / 3.
        # Keo (tr > 0): psi+ = nang luong toan phan (nhu amor); chi khac khi nen.
        return (0.5 * (lam + 2.0 * mu / 3.0) * tr_p ** 2
                + mu * (ufl.inner(e, e) - ufl.tr(e) ** 2 / 3.0))
    if args.split == "amor":
        return 0.5 * K2 * tr_p ** 2 + mu * ufl.inner(e_dev, e_dev)
    if args.split == "vol":
        # BO so hang lech.  Chi de chan doan duong nut; dinh luc khong dung duoc.
        return 0.5 * K2 * tr_p ** 2
    # full: khong tach gi ca
    return 0.5 * lam * ufl.tr(e) ** 2 + mu * ufl.inner(e, e)


if comm.rank == 0:
    print(f"  PHEP TACH NANG LUONG: --split {args.split}"
          + ("" if args.split == "amor"
             else "   *** BIEN THE CHAN DOAN -- DINH LUC KHONG DUNG DUOC"))


# ------------------------------------------------------- degradation function
if args.model == "AT2":
    c_w = 2.0                                   # normalisation for w(d)=d^2
    def w(dd):
        return dd ** 2
    def g(dd):
        return (1.0 - dd) ** 2 + 1e-7
elif args.model == "AT1":
    # Vong 12-J: AT1 (Pham-Amor-Marigo-Maurini 2011): w(d) = d, c_w = 8/3, g nhu AT2.
    # Co nguong dan hoi: d = 0 cho den khi H = 3 Gc/(16 ell), tuc sigma_c = sqrt(3 E Gc/(8 ell))
    # mot truc.  Can rang buoc 0 <= d <= 1 trong bo giai (vinewtonrsls, chan duoi d_old >= 0).
    if not _SNES_STYLE:
        raise SystemExit("AT1 can bo giai bat dang thuc vinewtonrsls (_SNES_STYLE)")
    c_w = 8.0 / 3.0                             # normalisation for w(d)=d
    def w(dd):
        return dd
    def g(dd):
        return (1.0 - dd) ** 2 + 1e-7
else:
    # Wu (2017) cohesive: g(d) = (1-d)^2 / [(1-d)^2 + a1 d (1 + a2 d)]
    # with a1 = 4 E Gc / (pi ell ft^2).  a2 = -0.5 gives linear softening.
    a1 = 4.0 * E0 * Gc / (np.pi * ell * ft ** 2)
    a2, a3 = -0.5, 0.0
    c_w = np.pi                                 # for w(d) = 2d - d^2
    if comm.rank == 0:
        print(f"  Wu cohesive: a1 = {a1:.2f}")
    def w(dd):
        return 2.0 * dd - dd ** 2
    def g(dd):
        num = (1.0 - dd) ** 2
        den = num + a1 * dd * (1.0 + a2 * dd + a2 * a3 * dd ** 2)
        return num / (den + 1e-9)

def _g_num(arr):
    """g(d) evaluated on a numpy array -- used only for the staggered
    convergence test, so it must match g() above exactly."""
    a = np.clip(arr, 0.0, 1.0)
    if args.model == "AT1":
        return (1.0 - a) ** 2 + 1e-7
    if args.model == "AT2":
        return (1.0 - a) ** 2 + 1e-7
    num = (1.0 - a) ** 2
    den = num + a1 * a * (1.0 + a2 * a + a2 * a3 * a ** 2)
    return num / (den + 1e-9)


# ------------------------------------------------------------- displacement BC
def bottom(x):
    return np.isclose(x[1], 0.0)


def top(x):
    return np.isclose(x[1], 1.0)


fdim = domain.topology.dim - 1
f_bot = mesh.locate_entities_boundary(domain, fdim, bottom)
f_top = mesh.locate_entities_boundary(domain, fdim, top)

V_uy, _ = V_u.sub(1).collapse()
V_ux, _ = V_u.sub(0).collapse()
zero = Function(V_uy)
zero.x.array[:] = 0.0
u_top = Function(V_uy)

zx = Function(V_ux)
zx.x.array[:] = 0.0
if args.load == "shear":
    # SENS: canh duoi ngam ca hai phuong; canh tren u_y = 0, u_x tang dan.
    u_top = Function(V_ux)
    bc_u = [
        dirichletbc(zero, locate_dofs_topological((V_u.sub(1), V_uy), fdim, f_bot), V_u.sub(1)),
        dirichletbc(zx, locate_dofs_topological((V_u.sub(0), V_ux), fdim, f_bot), V_u.sub(0)),
        dirichletbc(zero, locate_dofs_topological((V_u.sub(1), V_uy), fdim, f_top), V_u.sub(1)),
        dirichletbc(u_top, locate_dofs_topological((V_u.sub(0), V_ux), fdim, f_top), V_u.sub(0)),
    ]
else:
    bc_u = [
        dirichletbc(zero, locate_dofs_topological((V_u.sub(1), V_uy), fdim, f_bot),
                    V_u.sub(1)),
        dirichletbc(u_top, locate_dofs_topological((V_u.sub(1), V_uy), fdim, f_top),
                    V_u.sub(1)),
    ]
# Dieu kien ngam theo phuong x.  Xem patch_a_grip.py de biet vi sao co lua chon.
if args.load == "shear":
    pass
elif args.grip == "clamp":
    # u_x = 0 tren ca hai canh ngam: chan truot ngang, giu mau o mode I.
    bc_u.append(dirichletbc(zx, locate_dofs_topological((V_u.sub(0), V_ux), fdim, f_bot),
                            V_u.sub(0)))
    bc_u.append(dirichletbc(zx, locate_dofs_topological((V_u.sub(0), V_ux), fdim, f_top),
                            V_u.sub(0)))
else:
    # Mot nut goc: du de co nghiem duy nhat, nhung hai canh ngam truot ngang tu do.
    corner = mesh.locate_entities_boundary(
        domain, 0, lambda x: np.isclose(x[0], 0.0) & np.isclose(x[1], 0.0))
    bc_u.append(dirichletbc(zx, locate_dofs_topological((V_u.sub(0), V_ux), 0, corner),
                            V_u.sub(0)))
if args.load == "surfing":
    # Vong 12-G: thay toan bo dieu kien bien bang u = truong K tren bien ngoai.
    # Mat khe hinh hoc (y = 0.5, 0 < x < 0.5) khong nam tren bien ngoai -> tu do.
    if args.notch != "geom":
        raise SystemExit("--load surfing chi dung voi --notch geom")
    _f_out = mesh.locate_entities_boundary(
        domain, fdim, lambda x: (np.isclose(x[0], 0.0) | np.isclose(x[0], 1.0)
                                 | np.isclose(x[1], 0.0) | np.isclose(x[1], 1.0)))
    u_surf = Function(V_u)
    bc_u = [dirichletbc(u_surf, locate_dofs_topological(V_u, fdim, _f_out))]
    _kap = (3.0 - 4.0 * nu) if getattr(args, "plane", "strain") != "stress" else (3.0 - nu) / (1.0 + nu)
    _Ep = E0 / (1.0 - nu ** 2) if getattr(args, "plane", "strain") != "stress" else E0
    _hS = L / nx
    _Gfac = args.surf_g if args.surf_g > 0 else 1.0 + _hS / (2.0 * ell)
    _K_ap = np.sqrt(_Gfac * Gc * _Ep)
    _da = args.surf_da if args.surf_da > 0 else ell / 4.0
    _yc = 0.5 + 0.5 * _GEOM_EPS        # mat duoi y = 0.5 -> theta = -pi, ban sao -> +pi
    _surf_x = [0.5, 0.0]

    def _surf_set(step):
        _Ks = _K_ap * min(1.0, step / float(max(1, args.surf_nr)))
        _xs = 0.5 + _da * max(0, step - args.surf_nr)
        _surf_x[:] = [_xs, _Ks]

        def _uk(x):
            dx = x[0] - _xs
            dy = x[1] - _yc
            r = np.sqrt(dx ** 2 + dy ** 2)
            th = np.arctan2(dy, dx)
            c = _Ks / (2.0 * mu) * np.sqrt(r / (2.0 * np.pi)) * (_kap - np.cos(th))
            return np.vstack([c * np.cos(th / 2.0), c * np.sin(th / 2.0)])
        u_surf.interpolate(_uk)
        u_surf.x.scatter_forward()
        return _xs
    if comm.rank == 0:
        print(f"  TAI: --load surfing  K_ap = {_K_ap:.6e}  (K^2/E' = {_Gfac:.6f} Gc)  "
              f"da = {_da:.6e} mm/buoc  nr = {args.surf_nr}  kappa = {_kap:.4f}  "
              f"E' = {_Ep:.6e}", flush=True)
if comm.rank == 0 and args.load == "shear":
    print("  TAI: --load shear (SENS)", flush=True)
elif comm.rank == 0:
    print(f"  DIEU KIEN NGAM: --grip {args.grip}"
          + ("  (u_x = 0 tren ca hai canh)" if args.grip == "clamp"
             else "  (mot nut goc -- canh ngam truot ngang tu do)"))

# ---------------------------------------------------------------- the notch
# The notch is imposed as d = 1 on a thin strip from the left edge to mid-span
# at mid-height.  This avoids meshing a slit and is standard practice.
# The notch half-thickness is a FIXED length, not 1.5 ell.  Tying it to ell
# made the specimen geometry change with the very parameter the acceptance
# test varies: halving ell also halved the notch thickness, so a peak that
# moved could not be attributed to the model rather than to the geometry.
_PORES = None


def notch(x):
    if args.notch == "round":
        # khia tron (vong 12-B): bien hinh hoc that, khong nut nao bi dat d = 1
        if comm.rank == 0:
            print("  NOTCH DOFS (nhan 0, cuc bo) = 0   --notch round", flush=True)
        return np.zeros(x.shape[1], dtype=bool)
    if args.notch == "geom":
        # khe hinh hoc: khong co nut nao bi dat d = 1
        if comm.rank == 0:
            print("  NOTCH DOFS (nhan 0, cuc bo) = 0   --notch geom", flush=True)
        return np.zeros(x.shape[1], dtype=bool)
    if getattr(args, "sharpnotch", False):
        # --n1 la SO BUOC TAI o chang min, khong phai so phan chia luoi.
        # Dung sai phai buoc vao luoi thuc: h = L / nx.
        _h = 1.0 / float(nx)
        _m = (np.abs(x[1] - 0.5) < 0.4 * _h) & (x[0] < 0.5 + 0.4 * _h)
    else:
        _m = ((x[1] > 0.5 - args.notchw) & (x[1] < 0.5 + args.notchw)
              & (x[0] < 0.5))
    if getattr(args, "pores", None):
        global _PORES
        if _PORES is None:
            _z = np.load(args.pores)
            _PORES = (_z["cx"], _z["cy"], _z["r"])
            if comm.rank == 0:
                print("  PORES: %d lo tu %s   do rong = %.2f%%"
                      % (len(_PORES[0]), args.pores, 100.0 * float(_z["por"])),
                      flush=True)
        _cx, _cy, _r = _PORES
        for _k in range(len(_cx)):
            _m = _m | ((x[0] - _cx[_k]) ** 2 + (x[1] - _cy[_k]) ** 2 < _r[_k] ** 2)
    try:
        if comm.rank == 0:
            print("  NOTCH DOFS (nhan 0, cuc bo) = %d   sharp=%s"
                  % (int(_m.sum()), getattr(args, "sharpnotch", False)), flush=True)
    except Exception:
        pass
    return _m
notch_dofs = fem.locate_dofs_geometrical(V_d, notch)

# Reporting masks.
#
# "max damage outside the notch" turned out to be useless: it is dominated by
# the boundary layer of the imposed d = 1 strip, which sits at a fixed value
# and never moves, so it reported a frozen crack while the tip was in fact
# advancing.  The same trap caught the H diagnostic, whose global maximum is
# the notch-tip singularity -- inside the region where d is imposed.
#
# So both are measured strictly AHEAD of the tip instead.
_xc = V_d.tabulate_dof_coordinates()
x_tip = 0.5
ahead = (_xc[:, 0] > x_tip + 3.0 * ell) & (np.abs(_xc[:, 1] - 0.5) < 6.0 * ell)
free_mask = np.ones(d.x.array.size, dtype=bool)
free_mask[notch_dofs] = False
ahead = ahead & free_mask
# Mat na tuong ung tren DG0, theo TAM PHAN TU.  Cua so da doi hoi
# x > 0.5 + 3 ell nen khong chong len vet khia (x < 0.5); khong can free_mask.
_xH = _H_xyz()
ahead_H = ((_xH[:, 0] > x_tip + 3.0 * ell)
           & (np.abs(_xH[:, 1] - 0.5) < 6.0 * ell))
_xs_ahead = _xc[:, 0]
one = Function(V_d)
one.x.array[:] = 1.0
bc_d = [dirichletbc(one, notch_dofs)]

# ------------------------------------------------------------- the two problems
v = ufl.TestFunction(V_u)
du = ufl.TrialFunction(V_u)
a_u = ufl.inner(g(d) * sigma0(du), eps(v)) * ufl.dx
L_u = ufl.inner(Constant(domain, PETSc.ScalarType((0.0, 0.0))), v) * ufl.dx
prob_u = LinearProblem(a_u, L_u, bcs=bc_u, u=u,
                       petsc_options_prefix="u_",
                       petsc_options={"ksp_type": "cg", "pc_type": "hypre",
                                      "ksp_rtol": 1e-10})

q = ufl.TestFunction(V_d)
Gc_c = Constant(domain, PETSc.ScalarType(Gc))
ell_c = Constant(domain, PETSc.ScalarType(ell))

# Build the ENERGY as a form and differentiate the form.
#
# The previous version called ufl.derivative(g(d), d, q) on a bare expression.
# ufl.derivative is meant for forms; on an expression it does not raise but it
# does not give the Gateaux derivative of the functional either, so the damage
# equation lost its driving term and d never moved.  Symptom: d frozen at its
# notch boundary-layer value for every load step, with the staggered loop
# exiting after 2 iterations because nothing changed.
if args.hspace == "quad":
    # H tren phan tu cau phuong: so hang g(d) H PHAI tich phan bang dung quy tac
    # bac _QDEG (UFL doi bac cau phuong khop voi phan tu cau phuong).  So hang
    # Gc la da thuc, giu ufl.dx nhu cu.
    E_damage = (g(d) * H * ufl.dx(metadata={"quadrature_degree": _QDEG})
                + Gc_c / c_w * (w(d) / ell_c
                                + ell_c * ufl.inner(ufl.grad(d), ufl.grad(d))) * ufl.dx)
else:
    E_damage = (g(d) * H
                + Gc_c / c_w * (w(d) / ell_c
                                + ell_c * ufl.inner(ufl.grad(d), ufl.grad(d)))) * ufl.dx
F_d = ufl.derivative(E_damage, d, q)
J_d = ufl.derivative(F_d, d, ufl.TrialFunction(V_d))

if _SNES_STYLE:
    prob_d = NonlinearProblem(
        F_d, d, bcs=bc_d, J=J_d, petsc_options_prefix="d_",
        # CG with hypre, which is the configuration that ran without a single
        # SNES failure.  Switching to GMRES with a backtracking line search
        # was my own change, made on the theory that the Wu Jacobian is not
        # symmetric positive definite; it made things worse, not better, so
        # it is reverted.  Failures are still counted and reported below.
        petsc_options={"snes_type": "vinewtonrsls", "snes_rtol": 1e-8,
                       "snes_atol": 1e-10, "snes_max_it": args.dmaxit,
                       "ksp_type": "cg", "pc_type": "hypre",
                       "ksp_rtol": 1e-10})

    _lb_d = Function(V_d)
    _ub_d = Function(V_d)
    _ub_d.x.array[:] = 1.0

    def solve_damage():
        # Rang buoc d_old <= d <= 1 dat THANG vao bo giai thay vi cat sau.
        # d hien tai bang d_old o thoi diem nay (vong so le vua copy), nen
        # no vua la diem xuat phat kha thi vua la chan duoi.
        _lb_d.x.array[:] = d.x.array
        if args.bo_giai == "stag-omega":         # vong 13-U: can duoi = d dau buoc
            _lb_d.x.array[:] = _d_dau.x.array
        prob_d.solver.setVariableBounds(_lb_d.x.petsc_vec, _ub_d.x.petsc_vec)
        out = prob_d.solve()
        # A silently diverging solve looks exactly like "nothing happened",
        # which is the failure mode that cost us the last run.  Surface it.
        try:
            reason = prob_d.solver.getConvergedReason()
        except Exception:
            reason = None
        return reason
else:
    prob_d = NonlinearProblem(F_d, d, bcs=bc_d, J=J_d)
    solver_d = NewtonSolver(comm, prob_d)
    solver_d.rtol, solver_d.atol, solver_d.max_it = 1e-8, 1e-10, args.dmaxit
    solver_d.convergence_criterion = "incremental"

    def solve_damage():
        its, ok = solver_d.solve(d)
        return 1 if ok else -1

if args.dmaxit != 40 and comm.rank == 0:
    print(f"  DMAXIT: tran vong bo giai hu hong = {args.dmaxit} (mac dinh 40)", flush=True)

# ------------------------------------------------------------- reaction force
# Total vertical reaction on the driven edge, as internal virtual work against
# a virtual field that is 1 in y on that edge and 0 elsewhere.  This avoids
# indexing into the dof array of a blocked sub-space, which is the single most
# error-prone line in a script like this.
_ri, _Vr = (0, V_ux) if args.load == "shear" else (1, V_uy)
one_y = Function(_Vr)
one_y.x.array[:] = 1.0
bc_reac = dirichletbc(one_y,
                      locate_dofs_topological((V_u.sub(_ri), _Vr), fdim, f_top),
                      V_u.sub(_ri))
v_reac = Function(V_u)
v_reac.x.array[:] = 0.0
_set_bc(v_reac.x.array, [bc_reac])
v_reac.x.scatter_forward()
react_form = fem.form(ufl.inner(g(d) * sigma0(u), eps(v_reac)) * ufl.dx)

# ------------------------------------------ crack length by dissipated surface
# The threshold measure "furthest free dof with d > 0.5" is unusable.  The free
# dof adjacent to the imposed d = 1 notch strip sits above 0.5 from the very
# first step, so it reports a = h at step 1 and never moves -- exactly what the
# constant a = 0.0100 in the ell = 0.05 / nx = 100 run was.  The regularised
# crack surface
#       Gamma(d) = (1/c_w) * int ( w(d)/ell + ell |grad d|^2 ) dx
# is the phase field's own measure of crack area, and it is what the model
# actually dissipates.  Gamma at step 0 already contains the notch and its
# boundary layer, so Gamma - Gamma_0 is crack EXTENSION in mm, free of both the
# threshold artefact and the boundary layer.
Gamma_form = fem.form((1.0 / c_w) * (w(d) / ell_c
                      + ell_c * ufl.inner(ufl.grad(d), ufl.grad(d))) * ufl.dx)

# Gamma_0 is taken at the FIRST LOAD STEP, not from a relaxation solve at zero
# load.  The relaxation was tried and it destroyed the run: with H = 0 the
# functional loses convexity, because w(d) = 2d - d^2 is concave, so Newton
# walked to d = 1 over the whole plate.  Irreversibility then locked it there
# and every step reported d_tip = 1.000 at zero load before any loading had
# been applied.  Gamma_0 = 3.183 mm for a 0.5 mm notch was the symptom.
#
# Taking the baseline at step 1 measures crack EXTENSION from the initial
# state, which is what the quantity is for, and needs no extra solve.
# d is left at zero here.  Pre-setting d = 1 on the notch dofs looked
# harmless, since the Dirichlet condition imposes it during the solve anyway,
# but it hands Newton a discontinuous starting field and the line search then
# failed at every step (SNES -6 at steps 1 to 5, -3 at step 6).  Starting from
# d = 0 and letting the boundary condition do the work is the configuration
# that ran clean.
Gamma0 = None

# --load surfing (vong 12-G): tich phan J dang mien (Li, Shih, Needleman 1985)
#     J = int g(d) [ sigma0_ij u_i,1 q_,j - psi0 q_,1 ] dx,   psi0 = sigma0:eps/2,
# dung nang luong dan hoi THAT cua bai toan chuyen vi (a_u = g(d) sigma0:eps).
# q = 1 trong r < r1, tuyen tinh ve 0 tai r2, r tinh tu mui nut x_t (nut xa nhat
# tren hang y = 0.5 co d > 0.5).  Hai vanh: (0.05, 0.10) chinh, (0.03, 0.06) phu.
if args.load == "surfing":
    _qJ = [Function(V_d), Function(V_d)]
    _rJ = [(0.05, 0.10), (0.03, 0.06)]

    def _J_integrand(qf):
        _s0 = sigma0(u)
        _u1 = ufl.as_vector([ufl.grad(u)[0, 0], ufl.grad(u)[1, 0]])
        return g(d) * (ufl.dot(_u1, ufl.dot(_s0, ufl.grad(qf)))
                       - 0.5 * ufl.inner(_s0, eps(u)) * ufl.grad(qf)[0])
    _J_forms = [fem.form(_J_integrand(qf) * ufl.dx) for qf in _qJ]
    _line = np.abs(_xc[:, 1] - 0.5) < 0.5 * (L / nx)

    def _surf_J():
        _m = _line & (d.x.array > 0.5)
        xt = comm.allreduce(float(_xc[_m, 0].max()) if _m.any() else 0.5, op=MPI.MAX)
        out = []
        for (r1, r2), qf, fm in zip(_rJ, _qJ, _J_forms):
            r = np.hypot(_xc[:, 0] - xt, _xc[:, 1] - 0.5)
            qf.x.array[:] = np.clip((r2 - r) / (r2 - r1), 0.0, 1.0)
            qf.x.scatter_forward()
            out.append(comm.allreduce(fem.assemble_scalar(fm), op=MPI.SUM))
        return xt, out

# ---------------------------------------------------------------------- loop
# Damage initiates where the history H reaches this.  For the Wu model it
# should equal ft^2/(2E) exactly; printing both is a one-line check that the
# normalisation a1 and the constant c_w belong to the same model.
if args.model == "WU":
    H_crit = 2.0 * Gc / (np.pi * ell * a1)
elif args.model == "AT1":
    H_crit = 3.0 * Gc / (16.0 * ell)
    if comm.rank == 0:
        print(f"  AT1: nguong H_c = 3Gc/(16 ell) = {H_crit:.4e} ; "
              f"sigma_c = sqrt(3 E Gc/(8 ell)) = {np.sqrt(3*E0*Gc/(8*ell)):.4f}")
else:
    H_crit = Gc / (2.0 * ell)
if comm.rank == 0:
    print(f"  damage threshold H_crit = {H_crit:.4e} ; "
          f"ft^2/(2E) = {ft**2/(2*E0):.4e}")

hist = []
n_bad = 0
start_step = 1

# Diem kiem.  Moi nhan ghi mang CUC BO cua u, d, d_old, H (ca ghost) vao hai
# khe luan phien theo chan le cua buoc, ghi ra tep tam roi doi ten, nen may
# chet giua luc ghi van con mot khe tron ven.  Toa do bac tu do luu kem: chay
# tiep voi so nhan khac hay phan hoach khac thi dung lai, khong chay tiep sai.
import os as _os
_ck_dir = args.ckpt
_ck_funcs = (("u", u), ("d", d), ("d_old", d_old), ("H", H))
def _ck_xyz():
    return np.concatenate([V_u.tabulate_dof_coordinates().ravel(),
                           V_d.tabulate_dof_coordinates().ravel(),
                           _H_xyz().ravel()])
def _ck_path(slot):
    return _os.path.join(_ck_dir, f"r{comm.rank}of{comm.size}_s{slot}.npz")
def _ck_save(step):
    if not _ck_dir:
        return
    if comm.rank == 0:
        _os.makedirs(_ck_dir, exist_ok=True)
    comm.barrier()
    f = _ck_path(step % 2)
    tmp = f + ".tmp.npz"
    np.savez(tmp, step=step, n_bad=n_bad,
             gamma0=np.nan if Gamma0 is None else Gamma0,
             hist=np.array(hist, dtype=float).reshape(-1, 5), xyz=_ck_xyz(),
             **{k: fn.x.array for k, fn in _ck_funcs},
             **(_DD.luu() if _DD is not None else {}))
    _os.replace(tmp, f)
def _ck_remap(z):
    """Hoan vi cuc bo old -> new theo toa do, hoac None neu tap toa do khac."""
    nu, nd, nH = len(u.x.array) // 2, len(d.x.array), len(H.x.array)
    if (len(z["u"]) != 2 * nu or len(z["d"]) != nd or len(z["H"]) != nH
            or z["xyz"].size != 3 * (nu + nd + nH)):
        return None
    xo = z["xyz"].reshape(-1, 3); xn = _ck_xyz().reshape(-1, 3)
    out = {}
    for ten, a, b in (("u", 0, nu), ("d", nu, nu + nd), ("H", nu + nd, nu + nd + nH)):
        ko = np.round(xo[a:b], 10); kn = np.round(xn[a:b], 10)
        io = np.lexsort(ko.T[::-1]); i_n = np.lexsort(kn.T[::-1])
        if not np.array_equal(ko[io], kn[i_n]) or (len(io) > 1 and
                np.any(np.all(ko[io][1:] == ko[io][:-1], axis=1))):
            return None
        pm = np.empty(len(i_n), dtype=np.int64); pm[i_n] = io
        out[ten] = pm
    return out
# Diem kiem GIUA buoc (vong 14-C).  Trang thai giua hai vong staggered chi gom d va H:
# u duoc giai lai tu d (KSP xuat phat tu 0), d_old duoc ghi de dau moi vong.
def _ck_mid_path(slot):
    return _os.path.join(_ck_dir, f"r{comm.rank}of{comm.size}_mid{slot}.npz")
def _ck_mid_save(step, k):
    f = _ck_mid_path((k // args.ckpt_mid) % 2)
    tmp = f + ".tmp.npz"
    np.savez(tmp, step=step, k=k, xyz=_ck_xyz(), u=u.x.array, d=d.x.array, H=H.x.array)
    _os.replace(tmp, f)
    comm.barrier()
    # Chi de KIEM diem kiem: CKPT_MID_STOP="buoc:vong,..." thi dung ngay sau khi ghi.
    if f"{step}:{k}" in _os.environ.get("CKPT_MID_STOP", "").split(","):
        if comm.rank == 0:
            print(f"  CKPT-MID-STOP buoc {step} vong {k}", flush=True)
        comm.barrier()
        raise SystemExit(75)
def _ck_mid_load(step):
    """So vong da xong cua buoc `step` (0 neu khong co), nap d, H, u."""
    have = {}
    for slot in (0, 1):
        try:
            with np.load(_ck_mid_path(slot)) as z:
                if int(z["step"]) == step:
                    have[int(z["k"])] = slot
        except (OSError, KeyError, ValueError):
            pass
    ks = comm.allgather(sorted(have))
    chung = set(ks[0]).intersection(*map(set, ks[1:]))
    if not chung:
        return 0
    k = max(chung)
    with np.load(_ck_mid_path(have[k])) as z:
        same = np.array_equal(z["xyz"], _ck_xyz())
        perm = None if same else _ck_remap(z)
        if not comm.allreduce(1 if (same or perm is not None) else 0, op=MPI.MIN):
            raise SystemExit("PHAN HOACH KHAC diem kiem giua buoc -- khong chay tiep")
        for ten, fn in (("u", u), ("d", d), ("H", H)):
            a = z[ten]
            if perm is not None:
                a = (a.reshape(-1, 2)[perm["u"]].ravel() if ten == "u"
                     else a[perm[ten]])
            fn.x.array[:] = a
            fn.x.scatter_forward()
    if comm.rank == 0:
        print(f"  RESUME: giua buoc {step}, chay tiep tu vong {k + 1}", flush=True)
    return k
if args.ckpt_mid and (not _ck_dir or args.bo_giai != "staggered"):
    raise SystemExit("--ckpt-mid can --ckpt va --bo-giai staggered")
if args.resume:
    if not _ck_dir:
        raise SystemExit("--resume can --ckpt")
    _have = {}
    for slot in (0, 1):
        try:
            with np.load(_ck_path(slot)) as z:
                _have[int(z["step"])] = slot
        except (OSError, KeyError, ValueError):
            pass
    _steps = comm.allgather(sorted(_have))
    _common = set(_steps[0]).intersection(*map(set, _steps[1:])) if _steps else set()
    if not _common:
        raise SystemExit("KHONG CO DIEM KIEM CHUNG cho moi nhan -- chay lai tu dau")
    _s = max(_common)
    with np.load(_ck_path(_have[_s])) as z:
        _perm = None
        if z["xyz"].shape != _ck_xyz().shape or not np.array_equal(z["xyz"], _ck_xyz()):
            # Cung phan hoach nhung THU TU bac tu do cuc bo (nhat la ghost) co the
            # khac giua hai may.  Neu tap toa do trung khop thi anh xa lai theo toa
            # do; neu khac tap thi la phan hoach khac that -- dung.
            _perm = _ck_remap(z)
        # Cac phep allreduce phai goi tren MOI nhan (goi rieng nhan 0 la treo).
        _ok = comm.allreduce(0 if (_perm is None and not np.array_equal(z["xyz"], _ck_xyz()))
                             else 1, op=MPI.MIN)
        if not _ok:
            raise SystemExit("PHAN HOACH KHAC diem kiem -- khong chay tiep")
        _co_anh_xa = comm.allreduce(1 if _perm is not None else 0, op=MPI.MAX)
        if comm.rank == 0 and _co_anh_xa:
            print("  RESUME: thu tu bac tu do khac, anh xa lai theo toa do", flush=True)
        for k, fn in _ck_funcs:
            a = z[k]
            if _perm is not None:
                a = (a.reshape(-1, 2)[_perm["u"]].ravel() if k == "u"
                     else a[_perm["H" if k == "H" else "d"]])
            fn.x.array[:] = a
            fn.x.scatter_forward()
        n_bad = int(z["n_bad"])
        _dd_ck = {k: z[k] for k in z.files if k.startswith("doD_")}
        Gamma0 = None if np.isnan(float(z["gamma0"])) else float(z["gamma0"])
        hist = [tuple(r) for r in z["hist"]]
    start_step = _s + 1
    if comm.rank == 0:
        print(f"  RESUME: chay tiep tu buoc {start_step} (diem kiem buoc {_s})", flush=True)
V0 = functionspace(domain, ("DG", 0))
# Diem lay psi+ la diem noi suy cua V_H tren phan tu tham chieu, nen tu dung
# cho ca hai loai o: DG0 -> TAM phan tu (tu giac (1/2, 1/2), tam giac (1/3,
# 1/3)); P1/Q1 -> cac DINH (4 hay 3).  Tren tam giac P1, grad u hang trong
# phan tu nen psi+ hang tung phan tu: DG0 lay dung gia tri do, con P1 dua gia
# tri cua MOT phan tu vao moi dinh dung chung (phan tu ghi sau thang) -- cung
# lop tat noi suy nut nhu Q1.  Cap nhat H = max(H, psi+) la theo mang bac tu
# do, khong phu thuoc loai o.
if args.hspace == "quad":
    _ip = _QPTS
else:
    _ip = V_H.element.interpolation_points
    if callable(_ip):
        _ip = _ip()
psi_expr = fem.Expression(psi_pos(u), _ip)
psi_fn = Function(V_H)

# --hspace cg1l2: hinh chieu L2 cua psi+ len V_d.  M p = int psi+ q dx, ma tran
# khoi luong day du (khong don cheo), ve phai Gauss 2x2.  CG + Jacobi, rtol
# 1e-12: ma tran khoi luong dieu kien tot, sai so giai nho hon nhieu bac so voi
# moi chenh lech dang do.  Hinh chieu co the am hay vot (Gibbs) quanh mui khia;
# H = max(H, p) voi H khoi dau 0 nen gia tri am khong vao H.
if args.hspace == "cg1l2":
    _pq = ufl.TestFunction(V_d)
    prob_P = LinearProblem(
        ufl.inner(ufl.TrialFunction(V_d), _pq) * ufl.dx,
        ufl.inner(psi_pos(u), _pq) * ufl.dx(metadata={"quadrature_degree": _QDEG}),
        bcs=[], u=psi_fn, petsc_options_prefix="P_",
        petsc_options={"ksp_type": "cg", "pc_type": "jacobi", "ksp_rtol": 1e-12})

# --hspace cg1avg: psi+ tai TAM phan tu (DG0, dung diem cua dg0), roi
#     p_i = sum_{c chua i} |c| psi_c / sum_{c chua i} |c|.
# Moi nhan cong tren phan tu SO HUU, roi scatter_reverse (cong) gom phan cua cac
# nhan ve nut so huu: khong co "phan tu ghi sau", chi khac thu tu cong.
if args.hspace == "cg1avg":
    from dolfinx import la as _la
    _ip0 = V0.element.interpolation_points
    if callable(_ip0):
        _ip0 = _ip0()
    psi0_expr = fem.Expression(psi_pos(u), _ip0)
    psi0 = Function(V0)
    _nco = domain.topology.index_map(domain.topology.dim).size_local
    _dlv = np.asarray(V_d.dofmap.list)[:_nco]
    _c0 = np.asarray(V0.dofmap.list)[:_nco, 0]
    _area = fem.assemble_vector(fem.form(ufl.TestFunction(V0) * ufl.dx)).array[_c0].copy()
    _num = Function(V_d)
    _den = Function(V_d)
    _den.x.array[:] = 0.0
    np.add.at(_den.x.array, _dlv.ravel(), np.repeat(_area, _dlv.shape[1]))
    _den.x.scatter_reverse(_la.InsertMode.add)
    _den.x.scatter_forward()


# --hspace cg1nmax / cg1nmean (30/10/2026, nghien cuu F vong 3): tach "danh gia
# psi+ tai nut" khoi "ghi de".  Moi phan tu SO HUU danh gia psi+ tai cac nut cua
# no -- DUNG bieu thuc va diem cua --hspace cg1 (psi_expr, diem noi suy cua V_d) --
# roi o moi nut lay MAX (cg1nmax) hoac TRUNG BINH SO HOC (cg1nmean) qua moi phan
# tu chua nut.  Khong co "phan tu ghi sau": ket qua khong phu thuoc thu tu duyet.
# Song song: moi nhan chi duyet phan tu so huu (moi phan tu dem dung mot lan tren
# toan cuc), gop phan cua nut ghost ve nhan so huu (max: trao doi tuong minh
# qua MPI vi la.InsertMode chi co add/insert; mean: scatter_reverse cong), roi
# scatter_forward.  max khong phu thuoc phan hoach toi tung bit; mean chi khac
# thu tu cong (sai so lam tron).
if args.hspace in ("cg1nmax", "cg1nmean", "cg1nmax_xtip"):
    from dolfinx import la as _la
    _ncn = domain.topology.index_map(domain.topology.dim).size_local
    _celln = np.arange(_ncn, dtype=np.int32)
    _dln = np.asarray(V_d.dofmap.list)[:_ncn]
    _imn = V_d.dofmap.index_map
    _nown = _imn.size_local
    _l0n = _imn.local_range[0]
    _ghn = np.asarray(_imn.ghosts, dtype=np.int64)
    _own_rk = np.asarray(_imn.owners, dtype=np.int64)
    if args.hspace == "cg1nmean":
        _cntn = Function(V_d)
        _cntn.x.array[:] = 0.0
        np.add.at(_cntn.x.array, _dln.ravel(), 1.0)
        _cntn.x.scatter_reverse(_la.InsertMode.add)
        _cntn.x.scatter_forward()
    else:
        _gsel = [np.nonzero(_own_rk == r)[0] for r in range(comm.size)]

# --hspace cg1nmax_xtip (vong 11-G, 08/12/2026): nhu cg1nmax, tru cac nut V_d
# trong ban kinh 2h (Euclid) quanh mui khia (0.5, 0.5): o do psi+ = trung binh
# so hoc (luoi deu: = trong so dien tich) cua psi+ tai TAM cac phan tu chua nut
# (diem cua dg0).  Bo han gia tri nut ky di ~1/h o mui khia khoi phep lay max.
if args.hspace == "cg1nmax_xtip":
    _xd = V_d.tabulate_dof_coordinates()
    _tipn = np.hypot(_xd[:, 0] - 0.5, _xd[:, 1] - 0.5) <= 2.0 * (L / nx) * (1.0 + 1e-9)
    _ctip = np.nonzero(_tipn[_dln].any(axis=1))[0].astype(np.int32)
    _dtip = _dln[_ctip]
    _ip0t = V0.element.interpolation_points
    if callable(_ip0t):
        _ip0t = _ip0t()
    _psi0t = fem.Expression(psi_pos(u), _ip0t)
    _tipown = np.nonzero(_tipn[:_nown])[0]
    _ntip = int(comm.allreduce(len(_tipown)))   # tap the: moi nhan phai goi
    if comm.rank == 0:
        print(f"  XTIP: {_ntip} nut trong 2h quanh (0.5, 0.5) dung "
              f"TB psi+ tam phan tu", flush=True)


def _gop_ghost_cong(a):
    """Cong phan ghost cua mang cuc bo a ve nut so huu (cung kenh voi max)."""
    gv = a[_nown:]
    nhan = comm.alltoall([(_ghn[_gsel[r]], gv[_gsel[r]]) for r in range(comm.size)])
    loc = a[:_nown].copy()
    for gi, gval in nhan:
        if len(gi):
            np.add.at(loc, (gi - _l0n).astype(np.int64), gval)
    return loc


def _psi_nodal_cells():
    v = np.asarray(psi_expr.eval(domain, _celln)).reshape(_ncn, -1)
    if v.shape != _dln.shape:
        raise SystemExit(f"cg1n*: so diem {v.shape} khac dofmap {_dln.shape}")
    return v


def _psi_update():
    """psi+ cua vong so le hien tai vao psi_fn (tren V_H)."""
    if args.hspace in ("cg1nmax", "cg1nmax_xtip"):
        v = _psi_nodal_cells()
        a = np.full(len(psi_fn.x.array), -np.inf)
        np.maximum.at(a, _dln.ravel(), v.ravel())
        gv = a[_nown:]
        gui = [(_ghn[_gsel[r]], gv[_gsel[r]]) for r in range(comm.size)]
        nhan = comm.alltoall(gui)
        loc = a[:_nown]
        for gi, gval in nhan:
            if len(gi):
                np.maximum.at(loc, (gi - _l0n).astype(np.int64), gval)
        if args.hspace == "cg1nmax_xtip":
            pc = (np.asarray(_psi0t.eval(domain, _ctip)).reshape(len(_ctip), -1)[:, 0]
                  if len(_ctip) else np.zeros(0))
            sm = np.zeros(len(psi_fn.x.array))
            ct = np.zeros(len(psi_fn.x.array))
            np.add.at(sm, _dtip.ravel(), np.repeat(pc, _dtip.shape[1]))
            np.add.at(ct, _dtip.ravel(), 1.0)
            sm, ct = _gop_ghost_cong(sm), _gop_ghost_cong(ct)
            loc[_tipown] = sm[_tipown] / ct[_tipown]
        psi_fn.x.array[:_nown] = np.where(np.isfinite(loc), loc, 0.0)
        psi_fn.x.scatter_forward()
    elif args.hspace == "cg1nmean":
        v = _psi_nodal_cells()
        psi_fn.x.array[:] = 0.0
        np.add.at(psi_fn.x.array, _dln.ravel(), v.ravel())
        psi_fn.x.scatter_reverse(_la.InsertMode.add)
        psi_fn.x.array[:_nown] /= _cntn.x.array[:_nown]
        psi_fn.x.scatter_forward()
    elif args.hspace == "cg1l2":
        prob_P.solve()
    elif args.hspace == "cg1avg":
        psi0.interpolate(psi0_expr)
        _num.x.array[:] = 0.0
        np.add.at(_num.x.array, _dlv.ravel(),
                  np.repeat(_area * psi0.x.array[_c0], _dlv.shape[1]))
        _num.x.scatter_reverse(_la.InsertMode.add)
        _num.x.scatter_forward()
        psi_fn.x.array[:] = _num.x.array / _den.x.array
    else:
        psi_fn.interpolate(psi_expr)

_B = None
if args.do_B:
    from vong11B import ChanDoanB
    _B = ChanDoanB(comm, domain, V_d, V_H, H, d, u, psi_fn, psi_pos, args.hspace, ell, L / nx,
                   args.do_B, args.out or "B", _QDEG, ghi_nguoc=args.ghi_nguoc,
                   dung_tip=args.dung_tip, dung_buoc=args.dung_buoc, psi_expr=psi_expr if args.hspace == "cg1" else None)
    _B.khoi_phuc(hist)
    if args.ghi_nguoc:
        def _psi_update():
            _v = np.asarray(psi_expr.eval(domain, _B.cells)).reshape(_B.nc, -1)
            psi_fn.x.array[:] = _B.ghi(_v, True)
        if comm.rank == 0:
            print("  B: --ghi-nguoc  (noi suy nut ghi de, thu tu o NGUOC)", flush=True)

if args.khong_lich_su and comm.rank == 0:
    print("  KHONG LICH SU: H := psi+ hien tai (khong max theo thoi gian), giu d >= d_cu", flush=True)

if args.bo_giai == "stag-omega":
    # Vong 13-U (du phong): staggered co gia toc.  d_{k+1} = clip(d_k + omega (d~ - d_k), d_n, 1),
    # d~ = nghiem bai hu hong voi can duoi d_n (dau buoc, khong phai vong truoc) de vuot qua co the
    # duoc keo lai; H = max(H_n, Pi_S psi+(u_k)) (khong khoa max qua cac vong).  Thoat cung tieu chi.
    if args.khong_lich_su or not _SNES_STYLE:
        raise SystemExit("--bo-giai stag-omega: khong ho tro --khong-lich-su / DOLFINx cu")
    _d_dau, _H_dau_s = Function(V_d), Function(V_H)
    if comm.rank == 0:
        print(f"  BO GIAI: stag-omega (over-relaxation omega = {args.omega})", flush=True)

if args.bo_giai == "monolithic":
    # Vong 13-U.  Newton DONG THOI tren (u, d), mot he khoi (kind="mpi"), LU MUMPS.
    # Phan du: dung F_u (dan hoi suy giam) va F_d (nhu staggered); H trong F_d la
    # max(H_dau_buoc, Pi_S psi+(u_k)) tinh lai o moi lan danh gia phan du, voi Pi_S la
    # chinh _psi_update cua khong gian H da chon -> nghiem hoi tu la cung bai toan roi rac.
    # Jacobian: day du tru dH/du (Pi_S khong kha vi voi cg1nmax); khoi J_du thay bang
    # dao ham cua g(d) psi+(u) tai diem cau phuong (xap xi -> Newton khong chinh xac).
    # Rang buoc: vinewtonrsls, d_n <= d <= 1, u khong chan.
    if args.khong_lich_su or args.hspace == "quad" or not _SNES_STYLE:
        raise SystemExit("--bo-giai monolithic: khong ho tro --khong-lich-su / quad / DOLFINx cu")
    import dolfinx.fem.petsc as _fp
    _vu, _vd = ufl.TestFunction(V_u), ufl.TestFunction(V_d)
    _tu, _td = ufl.TrialFunction(V_u), ufl.TrialFunction(V_d)
    _Fu_m = ufl.inner(g(d) * sigma0(u), eps(_vu)) * ufl.dx
    _Fd_m = ufl.derivative(E_damage, d, _vd)
    _Fd_x = ufl.derivative(g(d) * psi_pos(u) * ufl.dx, d, _vd)
    _J_m = [[ufl.derivative(_Fu_m, u, _tu), ufl.derivative(_Fu_m, d, _td)],
            [ufl.derivative(_Fd_x, u, _tu), ufl.derivative(_Fd_m, d, _td)]]
    _prob_m = NonlinearProblem(
        [_Fu_m, _Fd_m], [u, d], bcs=list(bc_u) + list(bc_d), J=_J_m, kind="mpi",
        petsc_options_prefix="m_",
        petsc_options={"snes_type": "vinewtonrsls", "snes_linesearch_type": "basic",
                       "snes_rtol": 1e-9, "snes_atol": 1e-9, "snes_stol": 0.0,
                       "snes_max_it": 100, "ksp_type": "preonly", "pc_type": "lu",
                       "pc_factor_mat_solver_type": "mumps"})
    _H_dau = Function(V_H)
    _lbu, _ubu = Function(V_u), Function(V_u)
    _lbu.x.array[:] = PETSc.NINFINITY
    _ubu.x.array[:] = PETSc.INFINITY
    _lbd, _ubd = Function(V_d), Function(V_d)
    _ubd.x.array[:] = 1.0
    _xm = getattr(_prob_m, "x", None) or _prob_m._x
    _lb_m, _ub_m = _xm.duplicate(), _xm.duplicate()
    _bm, _fn0 = _prob_m.solver.getFunction()
    if not callable(_fn0):
        _f0, _a0, _k0 = _fn0
        _fn0 = lambda sn, x, b, _f=_f0, _a=_a0, _k=_k0: _f(sn, x, b, *_a, **(_k or {}))

    def _cap_nhat_H():
        _psi_update()
        psi_fn.x.scatter_forward()
        H.x.array[:] = np.maximum(_H_dau.x.array, psi_fn.x.array)
        H.x.scatter_forward()

    def _F_m(sn, x, b):
        _fp.assign(x, [u, d])
        u.x.scatter_forward()
        d.x.scatter_forward()
        _cap_nhat_H()
        _fn0(sn, x, b)
    _prob_m.solver.setFunction(_F_m, _bm)
    _n_cuu = 0
    _sao_u, _sao_d = Function(V_u), Function(V_d)

    def _giai_dong_thoi():
        _sao_u.x.array[:] = u.x.array
        _sao_d.x.array[:] = d.x.array
        _H_dau.x.array[:] = H.x.array
        prob_u.solve()                       # du doan dan hoi voi d_n (diem dau Newton)
        _lbd.x.array[:] = d.x.array
        _fp.assign([_lbu, _lbd], _lb_m)
        _fp.assign([_ubu, _ubd], _ub_m)
        _prob_m.solver.setVariableBounds(_lb_m, _ub_m)
        try:
            _prob_m.solve()
            r = _prob_m.solver.getConvergedReason()
            its = _prob_m.solver.getIterationNumber()
        except Exception as ex:
            if comm.rank == 0:
                print(f"  MONOLITHIC loi: {ex}", flush=True)
            r, its = -99, 0
        if r > 0:
            u.x.scatter_forward()
            d.x.scatter_forward()
            d.x.array[:] = np.clip(np.maximum(d.x.array, _lbd.x.array), 0.0, 1.0)
            _cap_nhat_H()
            return its, r
        u.x.array[:] = _sao_u.x.array        # that bai: tra ve dau buoc
        d.x.array[:] = _sao_d.x.array
        H.x.array[:] = _H_dau.x.array
        return its, r
    if comm.rank == 0:
        print("  BO GIAI: monolithic (Newton dong thoi u,d; vinewtonrsls; LU mumps)", flush=True)

_DD = None
if args.do_D:
    from do_D import DoD
    if args.bo_giai != "staggered":
        raise SystemExit("--do-D chi ho tro --bo-giai staggered")
    _DD = DoD(comm, domain, V_u, V_d, u, d, H, bc_u, g, sigma0, eps, psi_pos, Gc, ell, c_w,
              args.model, _QDEG if args.hspace == "quad" else None)
    if args.resume:
        _DD.khoi_phuc(_dd_ck)

for step in range(start_step, args.steps + 1):
    ubar = float(_ramp[step - 1])
    u_top.x.array[:] = ubar
    if args.load == "surfing":
        ubar = _surf_set(step)
    if _DD is not None:
        _DD.truoc()

    _k0 = _ck_mid_load(step) if (args.ckpt_mid and args.resume and step == start_step) else 0
    for k in range(_k0, args.maxstagg):                    # staggered loop
        if args.bo_giai == "monolithic" and k == 0:        # vong 13-U
            _km, reason = _giai_dong_thoi()
            if reason > 0:
                k = _km - 1                                # in "stagg" = so vong Newton
                break
            _n_cuu += 1
            if comm.rank == 0:
                print(f"  CUU step {step}: monolithic SNES={reason} sau {_km} vong -> staggered", flush=True)
        if args.bo_giai == "stag-omega" and k == 0:        # vong 13-U
            _d_dau.x.array[:] = d.x.array
            _H_dau_s.x.array[:] = H.x.array
        if _DD is not None:
            _DD.vong_truoc()
        prob_u.solve()
        _psi_update()
        psi_fn.x.scatter_forward()
        H.x.array[:] = np.maximum(H.x.array, psi_fn.x.array)
        if args.khong_lich_su:                          # vong 12-M: bo lich su
            H.x.array[:] = psi_fn.x.array
        if args.bo_giai == "stag-omega":                # vong 13-U
            H.x.array[:] = np.maximum(_H_dau_s.x.array, psi_fn.x.array)
        H.x.scatter_forward()
        d_old.x.array[:] = d.x.array
        reason = solve_damage()
        d.x.scatter_forward()
        if args.bo_giai == "stag-omega":                # vong 13-U
            d.x.array[:] = np.clip(d_old.x.array + args.omega * (d.x.array - d_old.x.array),
                                   _d_dau.x.array, 1.0)
            d.x.scatter_forward()
            gn = _g_num(d.x.array)
            go = _g_num(d_old.x.array)
            dd = float(np.max(np.abs(gn - go))) if gn.size else 0.0
            dd = comm.allreduce(dd, op=MPI.MAX)
            if dd < 1e-6 and (args.stagtol is None or dd < args.stagtol):
                break
            continue
        # Irreversibility AND the physical bound 0 <= d <= 1.  Only the
        # lower bound was applied before, so d drifted to 1.372 on the
        # ell = 0.1 run: past d = 1 the Wu degradation function and its
        # Jacobian lose meaning, SNES then returned -3 or -6 at every step,
        # and the staggered loop exited after one iteration because nothing
        # could change.  Every number printed after that point was noise.
        d.x.array[:] = np.clip(np.maximum(d.x.array, d_old.x.array), 0.0, 1.0)
        d.x.scatter_forward()
        if _DD is not None:
            _DD.vong_sau()
        # Converge on the DEGRADATION, not on d.  With a1 ~ 2000 the Wu model
        # loses 86 % of its stiffness by d = 0.007, so a tolerance of 1e-4 on
        # |dd| lets the staggered loop exit while the mechanics is still
        # changing completely.  g(d) is what the displacement problem sees.
        gn = _g_num(d.x.array)
        go = _g_num(d_old.x.array)
        dd = float(np.max(np.abs(gn - go))) if gn.size else 0.0
        dd = comm.allreduce(dd, op=MPI.MAX)
        if dd < 1e-6 and (args.stagtol is None or dd < args.stagtol):
            break
        if args.ckpt_mid and (k + 1) % args.ckpt_mid == 0 and k + 1 < args.maxstagg:
            _ck_mid_save(step, k + 1)

    if step in (1, 40):
        # Chi cong cac bac tu do THUOC SO HUU: mang cuc bo con chua o ghost,
        # cong ca thi dem trung.
        _n = V_H.dofmap.index_map.size_local * V_H.dofmap.index_map_bs
        _seg = H.x.array[:_n]
        _hsum = comm.allreduce(float(_seg.sum()), op=MPI.SUM)
        _hmax = comm.allreduce(float(_seg.max()) if _n else 0.0, op=MPI.MAX)
        _hl2 = comm.allreduce(float((_seg ** 2).sum()), op=MPI.SUM) ** 0.5
        if comm.rank == 0:
            print(f"  H-INVARIANT step{step}: sum={_hsum:.12e} "
                  f"max={_hmax:.12e} L2={_hl2:.12e}", flush=True)

    if reason is not None and reason <= 0:
        n_bad += 1
    F = comm.allreduce(fem.assemble_scalar(react_form), op=MPI.SUM)
    if args.load == "surfing":
        # Cot F cua loaddisp = J (N/mm); cot u = xc.  Gs = Gc * Gamma (nang luong mat).
        _xt, _Js = _surf_J()
        _Gs = Gc * comm.allreduce(fem.assemble_scalar(Gamma_form), op=MPI.SUM)
        F = _Js[0]
        if comm.rank == 0:
            print(f"  SURF step {step:3d}  xc = {_surf_x[0]:.6f}  xt = {_xt:.6f}  "
                  f"K/Kap = {_surf_x[1]/_K_ap:.4f}  J = {_Js[0]:.6e}  J/Gc = {_Js[0]/Gc:.6f}  "
                  f"J2/Gc = {_Js[1]/Gc:.6f}  J/Gceff = {_Js[0]/(Gc*(1.0+_hS/(2.0*ell))):.6f}  "
                  f"Gs = {_Gs:.6e}", flush=True)
    # damage outside the notch: this measures CRACK GROWTH.  Reporting
    # d.x.array.max() would report the notch, which is 1 by construction.
    dah = d.x.array[ahead]
    dmax = comm.allreduce(float(dah.max()) if dah.size else 0.0, op=MPI.MAX)
    Hah = H.x.array[ahead_H]
    Hmax = comm.allreduce(float(Hah.max()) if Hah.size else 0.0, op=MPI.MAX)
    # crack extension, measured as dissipated surface minus the initial notch
    Gamma = comm.allreduce(fem.assemble_scalar(Gamma_form), op=MPI.SUM)
    if Gamma0 is None:
        Gamma0 = Gamma
    a_len = Gamma - Gamma0
    hist.append((ubar, F, dmax, a_len, k + 1))
    if _DD is not None:
        _DD.sau(step)
    if comm.rank == 0:
        print(f"  step {step:3d}  u = {ubar:.3e}  F = {F:8.4f}  "
              f"d_tip = {dmax:.3f}  a = {a_len:.4f}  "
              f"H/Hc = {Hmax/H_crit:8.2f}  stagg = {k+1}"
              + ("" if reason is None or reason > 0 else f"  SNES={reason}"))
    _ck_save(step)
    if _B is not None and _B.buoc(step, ubar, F):
        break
    Fs = np.abs(np.array([r[1] for r in hist]))
    if len(Fs) > 6 and Fs.max() > 0 and Fs[-1] < 0.25 * Fs.max() \
            and not (_chu_ky and _chu_ky[0] <= step <= _chu_ky[1]):
        if comm.rank == 0:
            print("  load has fallen below 25 % of peak -- stopping")
        break
    if n_bad > args.maxbad:
        if comm.rank == 0:
            print(f"  {n_bad} failed damage solves -- stopping, the remaining")
            print("  steps would only add noise")
        break

if comm.rank == 0:
    h = np.array(hist)
    Fabs = np.abs(h[:, 1])
    peak = Fabs.max()
    i_peak = int(np.argmax(Fabs))
    rose = i_peak > 0
    fell = i_peak < len(Fabs) - 1
    tag = args.out or f"{args.model}_ell{ell:g}"
    np.savetxt(f"loaddisp_{tag}.txt", h,
               header="u_mm  F_N_per_mm  dmax  crack_extension_mm  staggered_its")
    print("\n" + "=" * 60)
    print(f"  model {args.model}   ell = {ell} mm")
    print(f"  PEAK LOAD = {peak:.4f} N/mm   at step {i_peak+1} of {len(Fabs)}")
    print(f"  nominal peak stress = {peak / L:.4f} MPa   (f_t = {ft} MPa)")
    print(f"  expected for a half-ligament notch: {0.5*ft:.3f} MPa")
    # A peak is only a peak if the specimen actually broke.  The first
    # campaign printed "peak is real" for curves that ended at 97 % of their
    # maximum with d_tip below 0.10, i.e. for a plateau.  Two hard gates now:
    # the load must fall to below 60 % of the maximum, and damage must have
    # grown past 0.9 somewhere ahead of the notch.
    tail = Fabs[-1] / peak if peak > 0 else 1.0
    dfin = h[-1, 2]
    afin = h[-1, 3]
    print(f"  final load = {100*tail:.1f} % of peak ; final d ahead of the "
          f"tip = {dfin:.3f} ; crack extension = {afin:.4f} mm "
          f"({afin/ell:.1f} ell)")
    # The gate asks whether a crack ran, and it accepts either witness.
    # Requiring d > 0.9 alone was self-contradictory: the run stops when the
    # load falls below 25 % of peak, which happens while d at the measuring
    # points is still near 0.8, so a perfectly good fracture run was being
    # failed by its own stopping rule.
    cracked = dfin > 0.5 or afin > 2.0 * ell
    if not rose:
        print("  *** NO RISING BRANCH: the first load step is already past the")
        print("      peak.  Reduce --u1.  The value above is NOT the peak.")
    elif tail > 0.6 or not cracked:
        print("  *** NOT A FRACTURE PEAK: the load never fell below 60 % of")
        print("      its maximum, or no crack ran (d stayed under 0.5 and the")
        print("      crack grew less than 2 ell).  The maximum above is a")
        print("      plateau value, which is noise.")
        if h[-1, 0] > 0.95 * args.umax:
            print(f"      Raise --umax above {args.umax:.4f} mm (w_c = {w_c:.5f}).")
        else:
            print(f"      NOTE: the run stopped at u = {h[-1, 0]:.3e} mm of {args.umax:.4f} mm,")
            print("      so it ended early -- look at the failed damage solves below,")
            print("      not at umax.")
    else:
        print("  fracture peak confirmed: load fell past 60 % and a crack ran")
    if n_bad:
        print(f"  *** {n_bad} of {len(Fabs)} steps had a failed damage solve")
    if args.bo_giai == "monolithic":
        print(f"  MONOLITHIC: {_n_cuu} buoc phai cuu bang staggered (CUU)")
    print(f"  wrote loaddisp_{tag}.txt")
    print("=" * 60)

with io.XDMFFile(comm, f"damage_{args.model}_ell{ell:g}.xdmf", "w") as xf:
    xf.write_mesh(domain)
    xf.write_function(d)
