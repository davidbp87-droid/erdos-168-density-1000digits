#!/bin/sh
set -e
cd "$(dirname "$0")"
nice -n 10 python3 compute168.py 3600 1000 result_regen.json
nice -n 10 python3 verify168.py result_regen.json
python3 -c "import json; a=json.load(open('result168.json')); b=json.load(open('result_regen.json')); assert a['rho_digits']==b['rho_digits'] and a['fK']==b['fK']; print('REGEN MATCH')"
