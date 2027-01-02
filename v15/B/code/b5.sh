cd "$(dirname "$0")"
{ for n in 32 16 8 4; do for c in dg0 nmax quad; do [ "$c$n" = dg04 ] || echo "$c $n 1"; done; done; echo "dg0 32 2"; } | timeout 9000 xargs -P 4 -n 3 sh -c 'python3 b5.py "$0" "$1" "$2" > ../ket_qua/b5_$0_$1_$2.log 2>&1 || echo loi $0 $1 $2'
