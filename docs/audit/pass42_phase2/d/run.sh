W=/tmp/claude-1000/s/540458332330/scratchpad/audit42d; . $W/env.sh; side=$1; s=$2; shift 2; d=$W/syn/$s; o=$d/$side; mkdir -p $o
M="10 15"; [ $s = pos ] && M="10 7 8 15"
F=$(ls $W/syn/*.fna.gz); 
/usr/bin/time -f "%es %MKB" $PY -O $W/$side/investigations/tree_of_life/exp_a_order4_runner.py --synthetic-test-mode --lock-path $d/lock_$side.json --receipt-path $o/receipt.json --checkpoint-dir $o/ck --out-json $o/out.json --cache-dir $d/cache --fasta $F --opp-json $W/syn/synthetic_opp.json --masks $M --n-boot 2000 "$@" > $o/log.txt 2>&1; echo "$side $s exit $?"
