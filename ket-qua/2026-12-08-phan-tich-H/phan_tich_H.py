import numpy as np, glob, os, json
R='../2026-11-17-vong11-A/'
tags=['dg0','cg1','cg1l2','cg1avg','cg1nmax','cg1nmean']
def load(tag,nx):
    d=f"{R}B_KB_{tag}_geo{'_nx400' if nx==400 else ''}_n1/"
    f=glob.glob(d+'*_buoc.txt')[0]
    a=np.loadtxt(f,comments='#'); return a  # buoc u F A_H ... intH_T intH_B
def rank(x): return np.argsort(np.argsort(x))+1
def spear(a,b):
    ra,rb=rank(a),rank(b); n=len(a); return 1-6*np.sum((ra-rb)**2)/(n*(n**2-1))
out=[];res={}
for nx in (200,400):
    D={t:load(t,nx) for t in tags}
    ip=np.argmax(D['dg0'][:,2]); upk=D['dg0'][ip,1]
    it=np.argmin(np.abs(D['dg0'][:,1]-0.8*upk)); u08=D['dg0'][it,1]
    def at(t,u): a=D[t]; i=np.argmin(np.abs(a[:,1]-u)); return a[i]
    Fm=np.array([D[t][:,2].max() for t in tags]); 
    IH08=np.array([at(t,u08)[6]+at(t,u08)[7] for t in tags])
    IHpk=np.array([at(t,upk)[6]+at(t,upk)[7] for t in tags])
    IHself=np.array([D[t][np.argmax(D[t][:,2]),6]+D[t][np.argmax(D[t][:,2]),7] for t in tags])
    ell=0.01; area=32*ell**2
    rH=rank(-IH08); rF=rank(Fm)
    rho=spear(-IH08,Fm); rho_pk=spear(-IHpk,Fm); rho_self=spear(-IHself,Fm)
    out.append(f"\n## nx{nx}  (u_đỉnh DG0 = {upk:.4e}; bước trước đỉnh u = {u08:.4e}, 0,8·u_đỉnh = {0.8*upk:.4e})\n")
    out.append("| cách lưu | F_max | ∫H_R (0,8u) | H̃ trung bình | hạng H (giảm) | hạng F_max (tăng) | ∫H_R (u_đỉnh DG0) | ∫H_R (đỉnh riêng) |\n|---|---|---|---|---|---|---|---|")
    for i,t in enumerate(tags):
        out.append(f"| {t} | {Fm[i]:.2f} | {IH08[i]:.4e} | {IH08[i]/area:.4e} | {rH[i]} | {rF[i]} | {IHpk[i]:.4e} | {IHself[i]:.4e} |")
    same=int(np.sum(rH==rF))
    out.append(f"\nSpearman ρ(−H, F_max): bước 0,8u = **{rho:+.3f}** (số cách lưu cùng hạng {same}/6); tại u_đỉnh DG0 = {rho_pk:+.3f}; tại đỉnh riêng = {rho_self:+.3f}")
    res[nx]=rho
if all(r>=0.886 for r in res.values()): k='ỦNG HỘ giả thuyết'
elif all(r<=0.314 for r in res.values()): k='KHÔNG ỦNG HỘ giả thuyết'
else: k='LẪN'
out.append(f"\n**Kết luận (a), theo ngưỡng ghi trước: {k}** (ρ nx200 = {res[200]:+.3f}, nx400 = {res[400]:+.3f}).")
# (b)
def rich(f):
    f1,f2,f3=f; d1,d2=f2-f1,f3-f2
    if d1*d2<=0: return None
    p=np.log(d1/d2)/np.log(2); Fs=1.25 if 0.5<p<4 else 3.0
    Finf=f3+d2/(2**p-1); gci=Fs*abs(d2/f3)/(2**p-1)
    return p,Finf,gci*100,Fs
Q={'DG0':(768.10,733.41,716.74),'cực đại nút':(638.44,632.49,644.04),'trung bình nút':(714.08,694.34,691.33)}
out.append("\n## (b) Richardson (h/ℓ = 0,5; 0,25; 0,125)\n\n| đại lượng | p | F_∞ | GCI_fine % | Fs | ghi chú |\n|---|---|---|---|---|---|")
RR={}
for k,f in Q.items():
    r=rich(f); RR[k]=r
    if r is None:
        d=abs(f[2]-f[1]); out.append(f"| {k} | — | — | — | — | KHÔNG đơn điệu ({f}); Richardson không áp dụng; thay: F_∞≈f3={f[2]} ± |f3−f2|={d:.2f} ({100*d/f[2]:.2f} %) |")
    else:
        p,Fi,g,Fs=r; note='' if 0.5<p<4 else 'p ngoài (0,5; 4) → Fs=3'
        out.append(f"| {k} | {p:.3f} | {Fi:.2f} | {g:.2f} | {Fs} | {note} |")
if RR['DG0']:
    Finf=RR['DG0'][1]; out.append(f"\nF_∞(DG0) = {Finf:.2f}. Độ lệch e = (F_max−F_∞)/F_∞ (%):\n\n| cách lưu | nx200 | nx400 | nx800 |\n|---|---|---|---|")
    for k,f in Q.items(): out.append(f"| {k} | "+" | ".join(f"{100*(x-Finf)/Finf:+.2f}" for x in f)+" |")
    out.append("\nĐộ lệch cực đại nút / trung bình nút so với DG0 (%):\n\n| so với | cực đại nút nx200/400/800 | trung bình nút nx200/400/800 |\n|---|---|---|")
    out.append("| DG0 cùng lưới | "+" / ".join(f"{100*(Q['cực đại nút'][i]-Q['DG0'][i])/Q['DG0'][i]:+.2f}" for i in range(3))+" | "+" / ".join(f"{100*(Q['trung bình nút'][i]-Q['DG0'][i])/Q['DG0'][i]:+.2f}" for i in range(3))+" |")
    out.append(f"| F_∞(DG0) (nx800) | {100*(Q['cực đại nút'][2]-Finf)/Finf:+.2f} (ngưỡng 5 %) | {100*(Q['trung bình nút'][2]-Finf)/Finf:+.2f} (ngưỡng 2 %) |")
open('KET-QUA_bang.md','w').write("\n".join(out)); print("\n".join(out))
