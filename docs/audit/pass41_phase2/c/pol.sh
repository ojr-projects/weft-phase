cd /tmp/claude-1000/s/540458332330/scratchpad/audit41c
h=$(pgrep -f "MODE_none" ); for p in $(pgrep -f o3c.py); do tr '\0' '\n' < /proc/$p/environ | grep -q '^MODE=half20$' && kill -STOP $p && echo $p; done
