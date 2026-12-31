"""Doi chieu tap kiem A va phan C voi tieu chi khoa. python3 phan_tich.py"""
import csv, math, numpy as np
R='../ket_qua/'; rd=lambda f:list(csv.DictReader(l for l in open(R+f) if l[0]!='#'))
KA={('2','dg0'):(1.2675,3.70),('2','nmax'):(1.0925,6.05),('2','nmean'):(1.2075,5.27),('4','dg0'):(1.2025,3.30),('4','nmax'):(1.0225,2.44),('4','nmean'):(1.1350,3.10)}
def phanA():
    d={(r['ten'],r['cach']):r for r in rd('tap_kiem.csv')}; o=[]
    for (t,c),r in sorted(d.items()):
        k,cs=KA[r['ell_tren_h'].split('.')[0],c]; x=float(r['ell_dlnG_da']); q=k/math.sqrt(1+cs*x); y=float(r['ty_so'])
        r0=d[t,'dg0']; k0,c0=KA[r['ell_tren_h'].split('.')[0],'dg0']; e=100*(y/float(r0['ty_so'])-1); eq=100*(q/(k0/math.sqrt(1+c0*x))-1)
        o.append([t,r['hinh_hoc'],c,r['ell_tren_h'],f'{x:.4f}',int(x<=.1),f'{y:.4f}',f'{q:.4f}',f'{100*(y/q-1):.2f}',f'{e:.2f}',f'{eq:.2f}',f'{e-eq:.2f}',r['cham_tran']])
    w=csv.writer(open(R+'doi_chieu_A.csv','w')); w.writerow('ca,hinh_hoc,cach,ell_tren_h,x,trong_dk,F_so_tren_FG,F_luat_tren_FG,lech_%,e_so,e_luat,lech_e_diem_%,cham_tran'.split(',')); w.writerows(o)
    for z in o: print(*z)
    t=[z for z in o if z[5]]; print('MAX lech tai',max(abs(float(z[8])) for z in t),'MAX lech e',max(abs(float(z[11])) for z in t),'n',len(t))
def do():
    g={}
    for r in rd('gregoire_do.csv'): g.setdefault((r['D_danh_dinh'],r['khe']),[]).append(float(r['F_tren_b_N_mm']))
    return g
def phanC():
    g=do(); m={k:np.mean(v) for k,v in g.items()}; d=rd('gregoire_hieu_chinh.csv'); o=[]
    for c in ('dg0','nmax'):
        T={}
        for r in d:
            if r['cach']==c: D,al=r['ten'][1:].split('_'); T.setdefault((D,al),[]).append((math.log(float(r['Gc'])),math.log(float(r['F_max']))))
        f={k:(lambda x,v=sorted(v):np.interp(x,*zip(*v))) for k,v in T.items()}
        xs=np.linspace(math.log(.01),math.log(.033),4001); chi=[k for k in f if k[1]=='0.5']; ki=[k for k in f if k[1]=='0.2']
        x=min(xs,key=lambda x:sum((f[k](x)-math.log(m[k]))**2 for k in chi)); rm=lambda ks:math.sqrt(np.mean([(f[k](x)-math.log(m[k]))**2 for k in ks]))
        print(c,'Gc*',round(math.exp(x),5),'RMS chinh',round(rm(chi),4),'RMS kiem',round(rm(ki),4))
        for k in sorted(f,key=lambda k:(k[1],int(k[0]))): F=math.exp(f[k](x)); cv=100*np.std(g[k],ddof=1)/m[k]; o.append([c,f'{math.exp(x):.5f}',*k,len(g[k]),f'{m[k]:.2f}',f'{cv:.1f}',f'{F:.2f}',f'{100*(F/m[k]-1):.1f}']); print(*o[-1])
    w=csv.writer(open(R+'doi_chieu_C.csv','w')); w.writerow('cach,Gc_hieu_chinh,D,khe,so_mau,F_do_N_mm,CV_%,F_so_N_mm,lech_%'.split(',')); w.writerows(o)
def phanD():
    """Quy tac do hut khong doi (tim sau): e cua moi ca so voi e cua SENT cung h/ell (noi suy theo log2), theo ell / day chang."""
    SE={2:-16.88,4:-13.76,8:-10.14,16:-7.13}; o=[]
    def it(n): x=math.log2(n); a=min(3,max(1,int(x+1e-9))); return SE[2**a]+(x-a)*(SE[2**(a+1)]-SE[2**a])
    for f in ('tap_kiem.csv','gregoire_du_bao_mu.csv','gregoire_hieu_chinh.csv'):
        d=rd(f); g={(r['ten'],r['Gc']):r for r in d if r['cach']=='dg0'}; co=set()
        for r in d:
            if r['cach']!='nmax' or (r['W'],r['a'],r['Gc'],r['ell_tren_h'],r['nu']) in co: continue
            co.add((r['W'],r['a'],r['Gc'],r['ell_tren_h'],r['nu'])); e=100*(float(r['F_max'])/float(g[r['ten'],r['Gc']]['F_max'])-1); n=float(r['ell_tren_h'])
            o.append([f,r['ten'],r['Gc'],f'{n:.2f}',f"{float(r['ell'])/(float(r['W'])-float(r['a'])):.4f}",f'{e:.2f}',f'{it(n):.2f}',f'{e-it(n):.2f}'])
    o.sort(key=lambda z:float(z[4])); w=csv.writer(open(R+'quy_tac_do_hut.csv','w')); w.writerow('tep,ca,Gc,ell_tren_h,ell_tren_day_chang,e_%,e_SENT_%,lech_diem'.split(',')); w.writerows(o)
    for t,c in (('<=0.1',lambda x:x<=.1),('>0.1',lambda x:x>.1)):
        z=[abs(float(q[7])) for q in o if c(float(q[4]))]; e=[float(q[5]) for q in o if c(float(q[4]))]; print(t,len(z),'max lech',max(z),'e',min(e),max(e),'lech co dau',min(float(q[7]) for q in o if c(float(q[4]))),max(float(q[7]) for q in o if c(float(q[4]))))
if __name__=='__main__':
    import sys
    for z in sys.argv[1:]: globals()['phan'+z]()
