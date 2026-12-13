"""Offline regressions for the saved-run viewer, the 2D labels and the drag decorations."""
import json
import os
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import avw_analysis as A
import vina_gui as G
from test_diagram import _ben_diagram


def _protein_lines():
    return [l for l in (ROOT / 'examples/3PTB.pdb').read_text().splitlines() if l.startswith('ATOM')]


def _ben_mol():
    lines = (ROOT / 'examples/3PTB.pdb').read_text().splitlines()
    ben = [l for l in lines if l.startswith('HETATM') and l[17:20] == 'BEN']
    return Chem.MolFromPDBBlock('\n'.join(ben + ['END']) + '\n', removeHs=True)


def test_saved_runs_reopen_multiple_runs_without_engine_or_writes(tmp_path, monkeypatch):
    monkeypatch.setattr(G, 'RUNS', str(tmp_path))
    monkeypatch.setattr(G, 'JOBS', {})
    def no_engine(*a, **k): raise AssertionError('Viewing saved runs must not call the engine')
    monkeypatch.setattr(G, 'start_job', no_engine)
    ids = ['20261120-101020','20261119-092512','20261118-092512']
    for n, jid in enumerate(ids):
        out = tmp_path/jid/'results';out.mkdir(parents=True)
        (out/'ranked.csv').write_text('compound,vina,pose\nBEN,-7.5,1\n',encoding='utf8')
        (out/'validation.json').write_text(json.dumps({'target': f'Target {n}'}),encoding='utf8')
        if not n: continue
        (out/'poses.json').write_text(json.dumps({'BEN':[{'pose':1,'pdb':'pose data','mol':'mol data'}]}),encoding='utf8')
        (out/'receptor_used.pdb').write_text('ATOM      1\n',encoding='utf8')
    (tmp_path/'notes').mkdir()
    before = {p: (p.read_bytes(),p.stat().st_mtime_ns) for p in tmp_path.glob('*/*/*')}
    rows = G.saved_runs()
    assert [row['id'] for row in rows] == ids and [r['available'] for r in rows] == [False, True, True]
    assert G.restore_last_job() == ids[1]
    assert G.restore_job(ids[2])['target'] == 'Target 2' and set(G.JOBS) == set(ids[1:])
    assert G.results(ids[2])['ranked'][0]['vina'] == '-7.5'
    assert G.results(ids[2])['restored'] is True and G.results(ids[2])['run_date'] == '2026-11-18 09:25:12'
    assert G.restore_job('../outside') is None and G.restore_job(['20261118-092512']) is None and G.restore_job(ids[0]) is None
    assert {p: (p.read_bytes(),p.stat().st_mtime_ns) for p in tmp_path.glob('*/*/*')} == before


@pytest.mark.parametrize('style,fmt,label',[('journal','title',['Asp','189']),('journal','upper',['ASP','189']),('journal','one',['D','189']),('classic','title',['Asp189']),('classic','upper',['ASP189']),('classic','one',['D189'])])
def test_hide_chain_changes_only_label_not_residue_ids_or_interactions(style,fmt,label):
    opt = dict(style=style,labelformat=fmt,drag='1')
    a,old = _ben_diagram(opt)
    b,new = _ben_diagram({**opt,'labelchain':'off'})
    assert old == new
    ra,rb = map(ET.fromstring,(a,b))
    ns = {'s':'http://www.w3.org/2000/svg'}
    assert [e.get('data-residue') for e in ra.findall('s:circle[@data-residue]',ns)] == [e.get('data-residue') for e in rb.findall('s:circle[@data-residue]',ns)]
    assert [e.text for e in rb.findall('s:text[@data-residue-owner="Asp189:A"]',ns)]==label
    assert [e.attrib for e in ra.findall('s:line[@data-line-residue]',ns)]==[e.attrib for e in rb.findall('s:line[@data-line-residue]',ns)]


def test_hide_chain_does_not_alias_equal_residue_numbers_or_drop_insertion_codes():
    protein = _protein_lines()
    prot = [l[:21]+'B'+l[22:26]+'Q'+l[27:] for l in protein if l[17:26]=='ASP A 189']
    assert prot
    blank = [l[:21]+' '+l[22:26]+'R'+l[27:] for l in prot]
    svg, hits = A.diagram_svg(_ben_mol(), protein+prot+blank,
                              'duplicate residue numbers', {'drag':'1','labelchain':'off'})
    root = ET.fromstring(svg); ns={'s':'http://www.w3.org/2000/svg'}
    for owner, number in [('Asp189:A','189'), ('Asp189Q:B','189Q'), ('Asp189R','189R')]:
        assert [e.text for e in root.findall(f's:text[@data-residue-owner="{owner}"]',ns)] == ['Asp',number]
    assert any(i['res']=='ASP189Q' and i['chain']=='B' for i in hits)
