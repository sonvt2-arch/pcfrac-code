#!/bin/bash
# Vong 13-W: hoi quy gop moi co tren HEAD main. Dung: hoi_quy_vong13W.sh CA_FILE "NHOM..." OUT_DIR
# Moi ca: chay HEAD; DAT neu loaddisp + dong H-INVARIANT trung tung byte voi MOT tham chieu da luu cung lenh/so nhan;
# neu khong trung tham chieu nao (vd. may khac ho lam tron), chay lai ma ref_commit tren CUNG may va so HEAD vs ref.
set +e
CA=$(realpath "$1"); NHOM="$2"; D=$(realpath -m "$3"); mkdir -p "$D"
CODE=$(cd "$(dirname "$0")" && pwd); KQ=$(realpath "$CODE/../ket-qua"); WD=$(mktemp -d)
M="--model AT2 --ell 0.01 --nx 200 --grip clamp --split amor --sharpnotch --E 210000 --nu 0.3 --Gc 2.7 --n1 100 --u1 0.001 --load tension --steps 40 --umax 0.008 --notch geom"
N="${M/ --notch geom/}"; K="${M/--steps 40/--steps 5}"
W="--model WU --ell 0.05 --grip clamp --sharpnotch --n1 40 --load tension --split spectral --umax 0.011 --steps 40"
G="--ell 0.01 --nx 200 --grip clamp --split amor --sharpnotch --load tension --notch geom"
BL="$D/bang.tsv"
chay() { # $1 script $2 np $3 dir $4 args -> loaddisp path or empty; EXIT in $RC
  mkdir -p "$3"; ( cd "$3" && timeout 150m mpirun -n $2 python3 -u "$1" $4 < /dev/null > run.log 2>&1 ); RC=$?
  LD=$(ls "$3"/loaddisp_*.txt 2>/dev/null | head -1)
}
hinv() { grep -h 'H-INVARIANT' "$1" 2>/dev/null; }
grep -v '^#' "$CA" | while IFS='|' read t np g rc a refs; do
  [ -z "$t" ] && continue; case " $NHOM " in *" $g "*) ;; *) continue;; esac
  eval "A=\"$a\""; t0=$SECONDS
  chay "$CODE/benchmark_A.py" $np "$WD/$t/head" "$A"; RH=$RC; LH=$LD
  cp -f "$WD/$t/head/run.log" "$D/A_${t}.log"; [ -n "$LH" ] && cp -f "$LH" "$D/loaddisp_${t}.txt"
  kq="KHONG"; vs="-"; nref=0
  if [ $RH -eq 0 ] && [ -n "$LH" ]; then
    for f in $(cd "$KQ" && for x in $refs; do ls $x 2>/dev/null; done); do
      nref=$((nref+1)); rl="$KQ/$(dirname $f)/A_$(basename $f .txt | sed 's/^loaddisp_//').log"
      if cmp -s "$LH" "$KQ/$f" && { [ -z "$(hinv "$rl")" ] || diff -q <(hinv "$rl") <(hinv "$WD/$t/head/run.log") >/dev/null; }; then
        kq="DAT"; vs="luu:$f"; [ -z "$(hinv "$rl")" ] && vs="$vs(ref-khong-co-H-INV)"; break
      fi
    done
    if [ $kq = KHONG ]; then  # khong trung tham chieu luu nao -> so voi ma ref_commit chay tren cung may
      git -C "$CODE" show $rc:code/benchmark_A.py > "$WD/ref_$rc.py"
      chay "$WD/ref_$rc.py" $np "$WD/$t/ref" "$A"; RR=$RC
      [ -n "$LD" ] && cp -f "$LD" "$D/loaddisp_${t}_ref$rc.txt"; cp -f "$WD/$t/ref/run.log" "$D/A_${t}_ref$rc.log"
      if [ $RR -eq 0 ] && [ -n "$LD" ] && cmp -s "$LH" "$LD" && diff -q <(hinv "$WD/$t/ref/run.log") <(hinv "$WD/$t/head/run.log") >/dev/null; then
        kq="DAT"; vs="may:$rc(khong trung $nref tham chieu luu)"
      else vs="ref $rc EXIT=$RR; khac ca $nref tham chieu luu va ref"; fi
    fi
  else vs="HEAD EXIT=$RH"; fi
  printf '%s\t%s\t%s\t%s\t%ss\n' "$t" "$np" "$kq" "$vs" $((SECONDS-t0)) | tee -a "$BL"
  rm -rf "$WD/$t"
done
