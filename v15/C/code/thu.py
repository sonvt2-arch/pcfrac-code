"""Gom số từ $S/run thành CSV trong v15/C/ket_qua.  Dùng: python thu.py $S  (venv có numpy, h5py, meshio)."""
import csv, glob, os, re, shutil, subprocess, sys
import numpy as np

S = sys.argv[1]
out = os.path.join(os.path.dirname(__file__), "..", "ket_qua")


def ghi(ten, head, rows):
    with open(os.path.join(out, ten), "w") as f:
        w = csv.writer(f, lineterminator="\n"); w.writerow(head); w.writerows(rows)


c1, c2, dinh = [], [], []
for d in sorted(glob.glob(S + "/run/*")):
    ten = os.path.basename(d)
    if not os.path.exists(d + "/DONE") and ten != "reg":  # ponytail: ca dở không gom
        continue
    if ten == "reg":
        for h in ("dg0", "cg1nmax"):
            m = re.search(r"PEAK LOAD = *([\d.]+).*step (\d+)", open(f"{d}/{h}.log").read())
            if m:
                ref = {"dg0": 768.10, "cg1nmax": 638.44}[h]
                dinh.append([h, m[1], m[2], ref, f"{100 * (float(m[1]) / ref - 1):+.4f}"])
        continue
    log = open(d + "/log.txt").read()
    if ten.startswith("S_"):
        v = [(int(a), float(b), float(c)) for a, b, c in
             re.findall(r"SURF step +(\d+) .*?xt = ([\d.]+) .*?J/Gceff = ([-\d.]+)", log)]
        j = [c for a, _, c in v if 61 <= a <= 80]
        _, h, hl = ten.split("_")
        c1.append([h, hl, len(j), f"{np.mean(j):.4f}", f"{min(j):.4f}", f"{max(j):.4f}", f"{v[-1][1]:.4f}",
                   len(re.findall(r"SNES=-", log))])
    if ten.startswith("G_"):
        m = re.search(r"PEAK LOAD = *([\d.]+).*step (\d+)", log)
        som = not m  # chốt sớm (chot_som.sh): lấy đỉnh từ các dòng step
        if som:
            F = [(float(f), n) for n, f in re.findall(r"  step +(\d+) .*?F = +([\d.]+)", log)]
            top = max(F); m = (None, f"{top[0]:.4f}", top[1])
        x = glob.glob(d + "/damage_*.xdmf")[0]
        r = subprocess.run([sys.executable, S + "/pcfrac/code/goc_bien_chung.py", "--ell", "0.02", f"{ten}={x}"],
                           capture_output=True, text=True, check=True).stdout
        col = [c.strip() for c in [l for l in r.splitlines() if l.startswith(ten + " |")][0].split("|")]
        goc = col[1].split("(")[0].split("/")
        _, h, n = ten.split("_")
        c2.append([h, n, m[1], m[2], *[g.strip() for g in goc], col[-2], "co" if som else "khong"])
    if ten == "AH200":
        shutil.copy(d + "/tach_cot.csv", out + "/C3_tach_cot.csv")
if dinh: ghi("C0_hoi_quy.csv", ["luu", "F_max", "buoc", "tham_chieu", "lech_pct"], dinh)
if c1: ghi("C1_surfing.csv", ["luu", "h_ell", "so_buoc", "J_ti_so_tb", "min", "max", "xt_cuoi", "SNES_loi"], c1)
if c2: ghi("C2_ghi_de.csv", ["luu", "nx", "F_max", "buoc", "theta_2ell", "theta_4ell", "theta_6ell", "cham_canh", "chot_som"], c2)
print(len(dinh), len(c1), len(c2))
