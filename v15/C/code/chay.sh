#!/bin/bash
# Hàng đợi ca: chay.sh <tệp ca "tên|script|tham số"> ; mỗi ca 1 tiến trình, 4 ca song song.
# Biến: S = thư mục làm việc (có env/, pcfrac/). Ca có DONE thì bỏ qua (chạy lại được).
export OMP_NUM_THREADS=1 PCFRAC=$S/pcfrac/code PATH=$S/env/bin:$PATH CHAY=$(realpath "$(dirname "$0")")
mot() {
  IFS='|' read -r ten script args <<< "$1"
  d=$S/run/$ten; [ -e $d/DONE ] && return; mkdir -p $d; cd $d
  case $script in chay_AH.py) sc=$CHAY/chay_AH.py;; *) sc=$PCFRAC/$script;; esac
  $S/env/bin/python $sc $args --out $ten > log.txt 2>&1 && touch DONE || touch LOI
}
export -f mot
grep -v '^#' "$1" | xargs -d '\n' -P ${P:-4} -I{} bash -c 'mot "$@"' _ {}
