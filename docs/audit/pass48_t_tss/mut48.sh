set -e; n=$1 f=$2 a=$3 b=$4; D=$5/mut_$n; mkdir -p $D; cd /home/oliver/code/weft-phase
git archive 3574f31 investigations/tree_of_life/pos_lab investigations/tree_of_life/choice_lab investigations/tree_of_life/t_tss investigations/tree_of_life/TOL_STAGE0_LOCK.json tests/test_t_tss_p1_adversarial.py splits weft_phase $(git ls-tree --name-only 3574f31 investigations/ investigations/tree_of_life/ tests/ | grep __init__) | tar -x -C $D
cd $D; $6 - "$f" "$a" "$b" <<'P'
import sys; f,a,b=sys.argv[1:]
if f!='-':
    s=open(f).read(); assert s.count(a)>=1,(f,a); open(f,'w').write(s.replace(a,b,1))
P
if $6 -O -m unittest tests/test_t_tss_p1_adversarial.py >log 2>&1; then echo "$n: tests PASS"; else echo "$n: tests FAIL ($(grep -c '^\(FAIL\|ERROR\):' log)) $(grep -m1 '^\(FAIL\|ERROR\):\|Error:' log)"; fi
