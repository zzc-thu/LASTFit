from pathlib import Path
import json, csv
R=Path(__file__).resolve().parents[1]
t=json.loads((R/'results/operator_taylor/acceptance_gcl_04/analysis.json').read_text())
g=json.loads((R/'results/C02_repair/runs/acceptance_03/analysis.json').read_text())
print('TAYLOR_PRIMARY',json.dumps(t['cases'][0]['primary'],indent=2)[:2900])
print('GRID_METRICS',json.dumps(g['cases'][6],indent=2)[:5400])
print('GRID_SUMMARY_KEYS', list(g))
print('RUN_METADATA', (R/'results/operator_taylor/acceptance_gcl_04/suite_metadata.json').read_text(encoding='utf-8-sig')[:1000])
