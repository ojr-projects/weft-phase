P=/home/oliver/micromamba/envs/chimera/bin/python; cd /tmp/claude-1000/s/540458332330/scratchpad/audit41c
NW=3 $P -B replay.py > replay.log 2>&1
timeout 1500 $P -B verb.py > verb.log 2>&1
