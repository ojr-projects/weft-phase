P=/home/oliver/micromamba/envs/chimera/bin/python; cd /tmp/claude-1000/s/540458332330/scratchpad/audit41c
while ! grep -q ^pools setup.log; do sleep 2; done
NW=4 $P -B replay.py > replay.log 2>&1
$P -B verb.py > verb.log 2>&1 &
while pgrep -f "o3.py" >/dev/null; do sleep 3; done
NW=3 $P -B het.py > het.log 2>&1
wait
