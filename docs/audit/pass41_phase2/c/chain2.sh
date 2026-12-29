cd /tmp/claude-1000/s/540458332330/scratchpad/audit41c; while pgrep -f "o3b.py" >/dev/null; do sleep 3; done
NR=50 MODE=altGC,broad25 /home/oliver/micromamba/envs/chimera/bin/python -B o3b.py > o3_tails.log 2>&1
