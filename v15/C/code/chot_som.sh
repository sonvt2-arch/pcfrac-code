#!/bin/bash
# Ca G_* đã nứt (a >= 0,3 mm): ghi trường d từ tiến trình đang chạy (gdb); khi vết (d > 0,5) tới x >= 0,76 mm
# (đủ cửa sổ 6 ell từ x = 0,6 và dư 2 ell) thì dừng ca. Dùng: S=... bash chot_som.sh   (chạy nền)
CHAY=$(realpath "$(dirname "$0")")
declare -A cu
while :; do
  con=0
  for d in $S/run/G_*/; do
    d=${d%/}; c=$(basename $d); [ -e $d/DONE ] && continue; con=1
    dong=$(grep '  step ' $d/log.txt | tail -1)
    a=$(grep -oP '\ba = \K[\d.]+' <<<"$dong"); n=$(awk '{print $2}' <<<"$dong")
    awk -v a="${a:-0}" 'BEGIN{exit !(a>=0.3)}' || continue
    [ "${cu[$c]}" = "$n" ] && continue   # đã xem bước này
    p=$(pgrep -f "env/bin/python .*--out $c( |$)"); [ -n "$p" ] || continue
    rm -f $d/SNAP
    bash $CHAY/snap.sh $p "xf=io.XDMFFile(comm,f'damage_{args.model}_ell{ell:g}.xdmf','w'); xf.write_mesh(domain); xf.write_function(d); xf.close(); open('SNAP','w').write('ok')" >/dev/null
    for i in $(seq 900); do [ -e $d/SNAP ] && break; sleep 2; done
    [ -e $d/SNAP ] || { echo "$c: khong ghi duoc"; continue; }
    cu[$c]=$n
    x=$($S/venv/bin/python -I -c 'import h5py,sys,glob
f=h5py.File(glob.glob(sys.argv[1]+"/damage_*.h5")[0]); P=f["Mesh/mesh/geometry"][:]; d=f["Function/damage/0"][:].ravel(); print(P[d>0.5,0].max())' $d)
    echo "$c buoc $n a=$a x_vet=$x $(date -u +%H:%M)"
    awk -v x="$x" 'BEGIN{exit !(x>=0.76)}' || continue
    kill $p; sleep 5; rm -f $d/LOI; touch $d/DONE; echo "$c chot som"
  done
  [ $con = 0 ] && break
  sleep 120
done
