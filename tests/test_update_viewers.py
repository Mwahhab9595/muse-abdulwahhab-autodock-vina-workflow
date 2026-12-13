"""Offline regressions for the saved-run and external-complex viewers."""
import json
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

import pytest
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import external_complex as E
import vina_gui as G
from test_diagram import _ben_diagram


def complex_fixture(*, multi=False, order=True, conect=True, ambiguous=False):
    # The bundled trypsin / benzamidine coordinates: external file layouts, not docking results.
    # The PDB entry has connectivity only; encode explicit bond orders in the controlled fixture.
    pdb = (ROOT/'examples/3PTB.pdb').read_text().splitlines()
    protein = [l for l in pdb if l.startswith('ATOM')]
    ben = [l for l in pdb if l.startswith('HETATM') and l[17:20] == 'BEN']
    edges = [(0,1,2),(1,2,1),(2,3,2),(3,4,1),(4,5,2),(5,0,1),(0,6,1),(6,7,2),(6,8,1)]
    ids = [int(l[6:11]) for l in ben]
    bonds = [f'CONECT{ids[a]:5d}'+f'{ids[b]:5d}'*(n if order else 1) for a,b,n in edges] if conect else []
    extra = [l[:6]+f'{1800+i:5d}'+l[11:17]+'XX1'+l[20:22]+'   2'+l[26:] for i,l in enumerate(ben)] if ambiguous else []
    if multi:
        ben2 = [l[:30]+f'{float(l[30:38])+0.250:8.3f}'+l[38:] for l in ben]
        return '\n'.join(['MODEL        2', *protein, *ben,*extra,'ENDMDL','MODEL        7',*protein,*ben2,*extra,'ENDMDL',*bonds,'END',''])
    return '\n'.join([*protein,*ben,*extra,*bonds,'END',''])


def test_external_single_combined_pdb_has_original_coordinates_and_usable_2d():
    text = complex_fixture()
    [model] = E.from_text(text)
    assert model['number'] is None and len(model['ligands']) == 1
    m, g, orders, lp = E.candidate([model], 1, 1)
    assert m is model and g['label'] == 'BEN 1 (chain A)'
    source = [l for l in text.splitlines() if l.startswith('HETATM')]
    assert [l for l in lp.splitlines() if l.startswith('HETATM')] == source
    mol = E.ligand_chemistry(g, orders)
    assert mol is not None and Chem.MolToSmiles(mol) == 'N=C(N)c1ccccc1'
    assert [(a.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED) for a in mol.GetAtoms()].count(False) == 0
    for i, line in enumerate(source):
        assert list(mol.GetConformer().GetAtomPosition(i)) == [float(line[n:n+8]) for n in (30,38,46)]
    payload = G.external_load({'pdb':text})
    view = G.external_view({'token':payload['token'],'pose':1,'ligand':1,'diagram': {}})
    assert view['svg'] and view['interactions']; ET.fromstring(view['svg'])
    assert 'external PDB' in view['svg'] and 'kcal/mol' not in view['svg']


@pytest.mark.parametrize('options', [{'conect':False}, {'order':False}])
def test_external_does_not_guess_missing_bonds_or_bond_orders(options):
    payload = G.external_load({'pdb':complex_fixture(**options)})
    p = {'token':payload['token'],'pose':1,'ligand':1}
    view = G.external_view(p)
    assert view['pdb'].startswith('HETATM') and view['receptor'].startswith('ATOM')
    assert not view['svg'] and not view['interactions'] and 'unavailable' in view['notice']


def test_external_selects_explicit_ligands_and_keeps_numbered_models_in_file_order():
    payload = G.external_load({'pdb':complex_fixture(multi=True,ambiguous=True)})
    assert [m['number'] for m in payload['models']] == [2,7]
    assert all(m['ligands'] == ['BEN 1 (chain A)', 'XX1 2 (chain A)'] for m in payload['models'])
    p = {'token':payload['token'],'ligand':1}
    a,b = (G.external_view({**p,'pose':i}) for i in (1,2))
    assert a['model'] == 2 and b['model'] == 7 and a['svg'] != b['svg']
    assert float(b['pdb'][30:38]) == pytest.approx(float(a['pdb'][30:38])+.25)
    with pytest.raises(ValueError): G.external_view({**p,'pose':1,'ligand':3})


@pytest.mark.parametrize('bad', ['ROOT\nENDROOT', 'MODEL        1\nENDMDL', 'MODEL        1\nMODEL        2\nENDMDL', 'MODEL        1\n', '\0', ''])
def test_external_rejects_unrecognized_inputs_without_writing_anything(bad, tmp_path, monkeypatch):
    monkeypatch.setattr(G, 'RUNS', str(tmp_path))
    with pytest.raises(ValueError): G.external_load({'pdb':bad})
    assert not list(tmp_path.iterdir())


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
    import avw_analysis as A
    model, = E.from_text(complex_fixture())
    _, group, orders, _ = E.candidate([model],1,1)
    prot = [l[:21]+'B'+l[22:26]+'Q'+l[27:] for l in model['protein'] if l[17:26]=='ASP A 189']
    assert prot
    blank = [l[:21]+' '+l[22:26]+'R'+l[27:] for l in prot]
    svg, hits = A.diagram_svg(E.ligand_chemistry(group,orders), model['protein']+prot+blank,
                              'duplicate residue numbers', {'drag':'1','labelchain':'off'})
    root = ET.fromstring(svg); ns={'s':'http://www.w3.org/2000/svg'}
    for owner, number in [('Asp189:A','189'), ('Asp189Q:B','189Q'), ('Asp189R','189R')]:
        assert [e.text for e in root.findall(f's:text[@data-residue-owner="{owner}"]',ns)] == ['Asp',number]
    assert any(i['res']=='ASP189Q' and i['chain']=='B' for i in hits)


def test_external_only_quotes_unambiguous_source_labelled_score():
    with_score = complex_fixture(multi=True).replace('MODEL        7', 'MODEL        7\nREMARK VINA RESULT: -7.25 0.0 0.0')
    with_score = 'REMARK VINA RESULT: -15.0 0.0 0.0\n'+with_score
    payload = G.external_load({'pdb':with_score})
    p = {'token':payload['token'],'ligand':1}
    assert G.external_view({**p,'pose':1})['vina_remark'] is None
    assert G.external_view({**p,'pose':2})['vina_remark'] == '-7.25'
    amb = 'REMARK VINA RESULT: -2.1 0.0 0.0\n'+complex_fixture(ambiguous=True)
    p['token'] = G.external_load({'pdb':amb})['token']
    assert G.external_view({**p,'pose':1})['vina_remark'] is None
