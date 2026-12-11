"""Export the NDD-Epi mechanism resource workbook as the website's data files.

Usage:   python export_dashboard_data.py "NDD-Epi mechanism resource v0.3.xlsx"
Needs:   pandas, numpy, openpyxl
Writes, next to this script:
  genes.json    one record per gene and variant type, all columns of sheet 'NDD-Epi resource (long)' except DROP
  columns.json  column dictionary: group, number format and the README definition where there is one
baselines.json (epilepsy baselines) is not touched: edit it by hand if the denominators change.
No value is recomputed: cells are copied from the workbook, floats rounded to 4 significant digits.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

SHEET = 'NDD-Epi resource (long)'
DROP = {'QC flags', 'ST11 inclusion/exclusion note'}  # internal review notes, not shown on the website
OUT = Path(__file__).resolve().parent
FMT = {'0.0%': 'percent', '0.0E+00': 'p', '0.00': 'decimal2', '0.000': 'decimal3', '0': 'integer'}


def clean(v):
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return None
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (int, np.integer)):
        return int(v)
    if isinstance(v, (float, np.floating)):
        v = float(v)
        if math.isinf(v):
            return 'Infinity' if v > 0 else '-Infinity'
        return float(f'{v:.4g}')
    return str(v)


def main(xlsx):
    wb = openpyxl.load_workbook(xlsx)
    ws = wb[SHEET]
    groups, names, cur = [], [], None
    for top, col in zip(ws[1], ws[2]):
        cur = top.value if top.value is not None else cur
        groups.append(cur)
        names.append(col.value)
    formats = []
    for j in range(len(names)):
        vals = [ws.cell(row=i, column=j + 1) for i in range(3, ws.max_row + 1)]
        seen = {c.number_format for c in vals if c.value is not None and not isinstance(c.value, str)}
        if any(isinstance(c.value, bool) for c in vals):
            formats.append('bool')
        elif seen:
            formats.append(FMT.get(sorted(seen)[0], 'number'))
        else:
            formats.append('text')
    readme = {}
    for row in wb['README'].iter_rows(values_only=True):
        if row[0] and len(row) > 1 and row[1]:
            readme[str(row[0]).strip()] = str(row[1]).strip()
    shared = 'Epilepsy (%, cluster), Carriers in cluster, Cluster domain / feature'
    for n in ('Epilepsy (%, cluster)', 'Carriers in cluster', 'Cluster domain / feature'):
        readme.setdefault(n, readme.get(shared))

    df = pd.read_excel(xlsx, sheet_name=SHEET, header=1)
    assert list(df.columns) == names, 'header rows changed'
    keep = [i for i, n in enumerate(names) if n not in DROP]
    rows = [{names[i]: clean(r[i]) for i in keep} for r in df.itertuples(index=False, name=None)]
    columns = [{'Column': names[i], 'Group': groups[i], 'Format': formats[i], 'Description': readme.get(names[i])} for i in keep]
    meta = [{'label': Path(__file__).name, 'value': Path(__file__).read_text(), 'type': 'code', 'lang': 'python'},
            {'label': 'Input', 'value': f'{Path(xlsx).name}, sheet {SHEET}'}]
    for name, data in (('genes', rows), ('columns', columns)):
        body = ',\n'.join(json.dumps(r, separators=(',', ':'), ensure_ascii=False, allow_nan=False) for r in data)
        (OUT / f'{name}.json').write_text('{"meta":' + json.dumps(meta, ensure_ascii=False) + ',\n"rows":[\n' + body + '\n]}\n', encoding='utf-8')
        print(f'{name}.json: {len(data)} rows')
    print(f'{len(keep)} of {len(names)} columns kept; left out: {sorted(DROP & set(names))}')


if __name__ == '__main__':
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
