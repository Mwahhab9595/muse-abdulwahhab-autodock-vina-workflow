"""Read-only import for viewing external receptor + ligand PDB complexes.

No docking, coordinate generation, score inference, external fetch, or disk writes.
"""
from collections import Counter
from math import isfinite
import re

MAX_TEXT = 12_000_000
MAX_MODELS = 60
WATER = {'HOH', 'WAT', 'DOD', 'H2O'}
_VINA_RESULT = re.compile(r'^REMARK\s+VINA RESULT:\s+([-+]?[0-9]+(?:\.[0-9]+)?)\s+[0-9]+(?:\.[0-9]+)?\s+[0-9]+(?:\.[0-9]+)?\s*$')


def _serial(s):
    try:
        v = int(s)
        if v > 0:
            return v
    except ValueError:
        pass
    raise ValueError('PDB atom serial numbers must be positive integers.')


def _bonds(lines):
    directed = Counter()
    for line in dict.fromkeys(l.rstrip() for l in lines):
        if line[:6] != 'CONECT':
            continue
        origin = _serial(line[6:11])
        for i in (11, 16, 21, 26):
            if line[i:i+5].strip():
                target = _serial(line[i:i+5])
                if target != origin:
                    directed[origin, target] += 1
    return directed


def _pdb(lines):
    return '\n'.join([*lines, 'END', ''])


def _model(number, lines, shared_conect):
    protein, ligands, serials = [], {}, set()
    for l in lines:
        record = l[:6]
        if record not in ('ATOM  ', 'HETATM'):
            continue
        if len(l) < 54 or not re.fullmatch(r'[A-Za-z0-9 ]', l[21]) or not re.fullmatch(r'-?\d+', l[22:26].strip()) or not re.fullmatch(r'[A-Za-z0-9 ]', l[26]) or not re.fullmatch(r'[A-Za-z0-9]{1,3}', l[17:20].strip()):
            raise ValueError(f'Model {number}: an atom record has an invalid residue or chain field.')
        if not l[12:16].strip() or len(l) > 160:
            raise ValueError(f'Model {number}: an atom record has an invalid name or length.')
        try:
            if not all(isfinite(float(l[i:i+8])) for i in (30, 38, 46)):
                raise ValueError
        except ValueError:
            raise ValueError(f'Model {number}: an atom has an invalid coordinate.') from None
        serial = _serial(l[6:11])
        if serial in serials:
            raise ValueError(f'Model {number}: atom serial numbers must be unique within a model.')
        serials.add(serial)
        key = (l[17:20].strip(), l[21], l[22:27].strip())
        if record == 'HETATM' and key[0].upper() in WATER:
            continue
        if l[16] != ' ':
            # Treat alternate locations within a model explicitly, never as multiple docked poses.
            # Blank/A are the displayed positions; any alternate in a ligand disables its 2D panel.
            if record == 'HETATM':
                ligands.setdefault(key, {'lines': [], 'alternate': False})['alternate'] = True
            if l[16] != 'A':
                continue
        if record == 'ATOM  ':
            protein.append(l)
        else:
            ligands.setdefault(key, {'lines': [], 'alternate': False})['lines'].append(l)
    if not protein:
        raise ValueError(f'Model {number} has no protein ATOM records. Export the protein and ligand together.')
    groups = []
    for (name, chain, residue), group in ligands.items():
        if len(group['lines']) < 2:
            continue
        groups.append({'label': f'{name} {residue}' + (f' (chain {chain})' if chain.strip() else ' (no chain)'), **group})
    if not groups:
        raise ValueError(f'Model {number} has no identifiable multi-atom ligand HETATM group. Export the protein and ligand together.')
    if len(groups) > 40:
        raise ValueError(f'Model {number} has too many possible ligand groups. Export the complex with only the docked ligand and receptor.')
    local = [l for l in lines if l.startswith('CONECT')]
    # An unambiguous exporter annotation can be quoted, not used to rank or score the import.
    # A global remark cannot be assigned to one model in a multi-model file.
    scores = [m.group(1) for l in lines if (m := _VINA_RESULT.fullmatch(l))]
    score = scores[0] if len(scores) == 1 and isfinite(float(scores[0])) else None
    return {'number': number, 'protein': protein, 'ligands': groups, 'bonds': _bonds(local or shared_conect), 'vina_remark': score}



def from_text(text):
    if not isinstance(text, str) or not text.strip() or len(text) > MAX_TEXT:
        raise ValueError('Choose a nonempty PDB file of up to 12 MB.')
    if '\x00' in text:
        raise ValueError('The file is not plain PDB text.')
    lines = text.splitlines()
    if any(l.startswith(('ROOT', 'ENDROOT', 'BRANCH', 'ENDBRANCH', 'TORSDOF')) for l in lines):
        raise ValueError('This looks like PDBQT. Export a combined protein–ligand PDB instead.')
    if not any(l[:6] == 'MODEL ' for l in lines):
        return [_model(None, lines, [])]
    raw, current, shared_conect, labels = [], None, [], set()
    for l in lines:
        record = l[:6]
        if record == 'MODEL ':
            model_id = l[10:14].strip() or l[6:].strip()
            if current is not None or not re.fullmatch(r'[1-9]\d{0,3}', model_id) or model_id in labels:
                raise ValueError('The PDB has missing, nested, or duplicate MODEL numbers.')
            labels.add(model_id)
            current = (int(model_id), [])
        elif record == 'ENDMDL':
            if current is None:
                raise ValueError('The PDB has an ENDMDL without a MODEL.')
            raw.append(current)
            current = None
        elif current is not None:
            current[1].append(l)
        elif record == 'CONECT':
            shared_conect.append(l)
        elif record in ('ATOM  ', 'HETATM'):
            raise ValueError('This PDB has atoms outside MODEL blocks. Export each pose as a complete complex.')
    if current is not None or not raw or len(raw) > MAX_MODELS:
        raise ValueError('Each MODEL needs an ENDMDL, with no more than 60 models per file.')
    return [_model(n, ls, shared_conect) for n, ls in raw]


def candidate(models, pose, ligand):
    if not 1 <= pose <= len(models) or not 1 <= ligand <= len(models[pose-1]['ligands']):
        raise ValueError('Choose a model and a ligand from this file.')
    model = models[pose-1]
    group = model['ligands'][ligand-1]
    lines = group['lines']
    ids = {_serial(l[6:11]) for l in lines}
    orders = {}
    for (a, b), count in model['bonds'].items():
        if a in ids and b in ids:
            edge = tuple(sorted((a, b)))
            orders[edge] = max(count, orders.get(edge, 0))  # reciprocal records are the same edge
    explicit = []
    for (a, b), count in sorted(orders.items()):
        if 1 <= count <= 3:
            explicit.append(f'CONECT{a:5d}'+f'{b:5d}' * count)
    return model, group, orders, _pdb([*lines, *explicit])


def ligand_chemistry(group, orders):
    """Trust a full, valid exporter graph with explicit multiple bonds or no implicit H.

    Legacy PDB CONECT can omit bond orders; a single-edge-only heavy atom graph is not proof of
    a saturated ligand. Never fill missing edges by atom proximity. Some exporters encode order
    by repeated targets within one direction; validate the resulting graph with both valence and
    connectivity. A ligand which fails these gates remains viewable as coordinates.
    """
    from rdkit import Chem
    ls = group['lines']
    if group['alternate'] or not (2 <= len(ls) <= 360) or not orders or max(orders.values()) > 3:
        return None
    try:
        m = Chem.MolFromPDBBlock(_pdb(ls), sanitize=False, removeHs=False, proximityBonding=False)
        if m is None or m.GetNumAtoms() != len(ls) or m.GetNumConformers() != 1:
            return None
        by_serial = {a.GetPDBResidueInfo().GetSerialNumber(): a.GetIdx() for a in m.GetAtoms()}
        if len(by_serial) != len(ls) or m.GetNumBonds():
            return None
        pos = m.GetConformer().GetPositions()
        rw = Chem.RWMol(m)
        types = [None, Chem.BondType.SINGLE, Chem.BondType.DOUBLE, Chem.BondType.TRIPLE]
        from math import dist
        for (s, t), order in orders.items():
            a, b = by_serial[s], by_serial[t]
            if not .55 < dist(pos[a], pos[b]) < 2.7:
                return None
            rw.AddBond(a, b, types[order])
        m = rw.GetMol()
        Chem.SanitizeMol(m)
        if len(Chem.GetMolFrags(m)) != 1 or any(a.GetNumRadicalElectrons() for a in m.GetAtoms()):
            return None
        if max(orders.values()) == 1 and any(a.GetNumImplicitHs() for a in m.GetAtoms()):
            return None
        # Do not add or infer stereochemistry not declared in this file.
        m = Chem.RemoveHs(m)
        Chem.RemoveStereochemistry(m)
        if not 2 <= m.GetNumAtoms() <= 120:
            return None
        return m
    except (KeyError, ValueError, RuntimeError):
        return None
