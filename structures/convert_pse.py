#!/usr/bin/env python3
"""Turn the PyMOL sessions in structures/pse/ into files the website can show.

Needs PyMOL's Python, e.g.  conda install -c conda-forge pymol-open-source
Run from anywhere:          python structures/convert_pse.py

Name each session <GENE>_<UniProt>_<model>_<version>.pse, for example HDAC5_Q9UQL6_F1_ratio.pse.
Per gene it writes, next to this script:
  <GENE>.pdb    coordinates (B-factor = AlphaFold pLDDT when one session still holds it, else 0)
  <GENE>.json   one colouring ("view") per session that shows something: per-residue cartoon
                colours, residues drawn as sticks or spheres, per-residue B values and a legend
and rewrites index.json, the list of genes with a structure that the website reads.

A session whose cartoon is a single colour with no sticks or spheres shows nothing on its own:
it is not offered as a view, but its coordinates and B-factors (pLDDT) are used.
All sessions of a gene must hold the same coordinates.
"""
import collections
import datetime
import json
import re
import sys
from pathlib import Path

import pymol2

HERE = Path(__file__).resolve().parent
PSE_DIR = HERE / 'pse'
NAME = re.compile(r'^(?P<gene>[A-Za-z0-9-]+)_(?P<uniprot>[A-Za-z0-9]+)_(?P<model>F\d+)_(?P<version>[A-Za-z0-9-]+)\.pse$')
LABELS = {'ratio': '3DNT ratio', 'mut': 'DNV positions', 'gray': 'Plain', 'grey': 'Plain'}
STICKS, SPHERES, SURFACE = 0, 1, 2  # PyMOL representation bits


def hexcol(rgb):
    return '#%02x%02x%02x' % tuple(max(0, min(255, round(255 * v))) for v in rgb)


def sig(x, n=4):
    return float(f'{x:.{n}g}')


def read_session(path):
    p = pymol2.PyMOL()
    p.start()
    try:
        cmd = p.cmd
        cmd.load(str(path))
        objs = [o for o in cmd.get_names('objects', enabled_only=1) if cmd.get_type(o) == 'object:molecule']
        if len(objs) != 1:
            raise SystemExit(f'{path.name}: expected one shown molecule object, found {objs}')
        obj = objs[0]
        obj_cc = cmd.get('cartoon_color', obj)
        atoms = []
        cmd.iterate(obj, 'atoms.append((chain, resv, resn, name, color, reps, b, s.cartoon_color))', space={'atoms': atoms})
        tuples = {}

        def rgb(c):
            if c not in tuples:
                tuples[c] = tuple(cmd.get_color_tuple(c))
            return tuples[c]

        res = collections.OrderedDict()
        for chain, resv, resn, name, color, reps, b, atom_cc in atoms:
            if atom_cc not in (None, -1):
                cc = atom_cc
            elif obj_cc not in ('default', '-1', -1):
                cc = obj_cc
            else:
                cc = color
            r = res.setdefault((chain, resv), {'resn': resn, 'colours': collections.Counter(), 'sticks': False, 'spheres': False,
                                               'surface': False, 'b': b})
            r['colours'][hexcol(rgb(cc))] += 1
            if name == 'CA':
                r['b'] = b
                r['ca_colour'] = hexcol(rgb(cc))
            r['sticks'] |= bool(reps >> STICKS & 1)
            r['spheres'] |= bool(reps >> SPHERES & 1)
            r['surface'] |= bool(reps >> SURFACE & 1)
        for r in res.values():
            r['colour'] = r.get('ca_colour') or r['colours'].most_common(1)[0][0]
        return {'coords': cmd.get_coords(obj), 'residues': res, 'pdb_plain': cmd.get_pdbstr(obj),
                'pdb_b0': (cmd.alter(obj, 'b=0'), cmd.get_pdbstr(obj))[1]}
    finally:
        p.stop()


def runs(residues):
    """[[chain, first resi, last resi, colour], ...] for consecutive residues of one colour."""
    out = []
    for (chain, resi), r in residues.items():
        if out and out[-1][0] == chain and out[-1][2] == resi - 1 and out[-1][3] == r['colour']:
            out[-1][2] = resi
        else:
            out.append([chain, resi, resi, r['colour']])
    return out


def legend(residues):
    """Continuous legend when the colour is a function of the B value, else the distinct colours."""
    by_b = collections.defaultdict(set)
    for r in residues.values():
        by_b[round(r['b'], 4)].add(r['colour'])
    colours = {r['colour'] for r in residues.values()}
    if len(colours) >= 3 and sum(len(c) == 1 for c in by_b.values()) >= 0.95 * len(by_b):
        lo, hi = min(by_b), max(by_b)
        stops = []
        for k in range(5):  # colour of the residue nearest to five evenly spaced values
            target = lo + k * (hi - lo) / 4
            near = min(residues.values(), key=lambda r: abs(r['b'] - target))
            stops.append([sig(near['b']), near['colour']])
        return {'type': 'continuous', 'stops': stops}
    counts = collections.Counter(r['colour'] for r in residues.values())
    return {'type': 'categorical', 'colours': [[c, n] for c, n in counts.most_common(12)]}


def main():
    sessions = collections.defaultdict(list)
    for path in sorted(PSE_DIR.glob('*.pse')):
        m = NAME.match(path.name)
        if not m:
            print(f'skipped {path.name}: name is not <GENE>_<UniProt>_<model>_<version>.pse', file=sys.stderr)
            continue
        sessions[m['gene']].append((m, path))
    index = {}
    for gene, items in sorted(sessions.items()):
        views, plain, ref, plddt_source = [], [], None, None
        for m, path in items:
            s = read_session(path)
            if ref is None:
                ref = s
            elif s['coords'].shape != ref['coords'].shape or abs(s['coords'] - ref['coords']).max() > 0.01:
                raise SystemExit(f'{path.name}: coordinates differ from the other sessions of {gene}')
            res = s['residues']
            bs = [r['b'] for r in res.values()]
            shows = len({r['colour'] for r in res.values()}) > 1 or any(r['sticks'] or r['spheres'] for r in res.values())
            if 1.5 < max(bs) <= 100 and min(bs) >= 0 and not shows and plddt_source is None:
                plddt_source = s
            if not shows:
                plain.append(path.name)
                continue
            chains = collections.OrderedDict()
            for (chain, resi), r in res.items():
                chains.setdefault(chain, []).append((resi, r['b']))
            values = {}
            for chain, lst in chains.items():
                resis = [x for x, _ in lst]
                contiguous = resis == list(range(resis[0], resis[0] + len(resis)))
                values[chain] = {'start': resis[0], 'v': [sig(b) for _, b in lst]} if contiguous else {'resi': resis, 'v': [sig(b) for _, b in lst]}
            version = m['version']
            views.append({
                'id': version, 'label': LABELS.get(version.lower(), version), 'session': f'pse/{path.name}',
                'runs': runs(res), 'sticks': [[c, i] for (c, i), r in res.items() if r['sticks']],
                'spheres': [[c, i] for (c, i), r in res.items() if r['spheres']],
                'surface': any(r['surface'] for r in res.values()), 'legend': legend(res), 'values': values})
        if not views and plddt_source is None:
            print(f'{gene}: no session shows anything and none holds pLDDT; nothing written', file=sys.stderr)
            continue
        pdb = plddt_source['pdb_plain'] if plddt_source else ref['pdb_b0']
        (HERE / f'{gene}.pdb').write_text(pdb)
        m0 = items[0][0]
        info = {'gene': gene, 'uniprot': m0['uniprot'], 'model': f"{m0['uniprot']}-{m0['model']}", 'pdb': f'{gene}.pdb',
                'plddt': plddt_source is not None, 'views': views, 'plain_sessions': plain,
                'converted': datetime.date.today().isoformat()}
        (HERE / f'{gene}.json').write_text(json.dumps(info, separators=(',', ':')))
        index[gene] = f'{gene}.json'
        print(f'{gene}: {len(views)} view(s) {[v["id"] for v in views]}; pLDDT {"yes" if plddt_source else "no"}; '
              f'plain sessions {plain}; {sum(len(v["runs"]) for v in views)} colour runs')
    (HERE / 'index.json').write_text(json.dumps({'genes': index}, indent=1))
    print('index.json lists', len(index), 'gene(s)')


if __name__ == '__main__':
    main()
