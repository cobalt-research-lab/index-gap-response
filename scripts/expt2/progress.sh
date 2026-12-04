#!/bin/sh
# usage: progress.sh STATUS PCT "note"   (atomic write of review/progress.d/experiment.json)
ROOT=.
F=$ROOT/review/progress.d/experiment.json
.venv/bin/python -I -c '
import json,sys
print(json.dumps({"stage":4,"name":"Experimental set expansion","status":sys.argv[1],"pct":int(sys.argv[2]),"note":sys.argv[3]}))
' "$1" "$2" "$3" > "$F.tmp" && mv "$F.tmp" "$F"
