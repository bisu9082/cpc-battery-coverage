"""Canonical structure-handling rule, shared by every audit script.

Elements are read from the molecule with explicit hydrogens added, so that
membership does not depend on whether a SMILES writes hydrogen explicitly.
Functional groups are matched on the molecule as written, where RDKit's
connectivity primitives already account for implicit hydrogens.

Multi-fragment structures are kept whole: a counterion is part of the
substance a worker handles.  One exception is applied, and it is named:
nitrogen mustard HN-3 (CAS 555-77-1) resolves to the hydrochloride, whereas
the agent is the free base; the free base is used.  With explicit hydrogens
the two give the same element set, so the exception does not alter any result.
"""
from rdkit import Chem, RDLogger
RDLogger.DisableLog('rdApp.*')

FREE_BASE = {"555-77-1"}
FG = [("Thioether","[#6][SX2][#6]"),("Thiocarbonyl","[SX1]=[CX2]=[SX1]"),
 ("beta-haloalkyl","[F,Cl,Br,I][CX4][CX4][SX2,NX3]"),("Haloalkane","[CX4][F,Cl,Br,I]"),
 ("Haloalkene","[CX3]=[CX3][F,Cl,Br,I]"),("Phosphoryl","[PX4]=[OX1]"),("P-F","[P][F]"),
 ("P-S","[PX4][SX2]"),("P-N","[PX4][NX3]"),("Organoarsenical","[#6][As]"),
 ("Nitrile","[NX1]#[CX2]"),("Tertiary amine","[NX3;H0;!$(N[#6]=[O,N,S])]([#6])([#6])[#6]"),
 ("Alcohol","[OX2H][CX4]"),("Ketone","[#6][CX3](=O)[#6]"),("Ester","[CX3](=O)[OX2][#6]"),
 ("Carboxylic acid","[CX3](=O)[OX2H1]"),("Ether","[OD2]([#6;!$([#6]=[O,S,N])])[#6;!$([#6]=[O,S,N])]"),("Aromatic ring","a1aaaaa1"),
 ("Nitro","[$([NX3](=O)(=O)[#6]),$([NX3+](=O)([O-])[#6])]"),("Amide","[CX3](=[OX1])[NX3]"),("Epoxide","C1OC1"),("Alkene","[CX3]=[CX3]")]
PAT = [(n, Chem.MolFromSmarts(s)) for n, s in FG]

import json as _json, os as _os
def load_structures(root='data'):
    """Resolver output, the battery panel, the hand-assigned structures, and
    the corrections that override resolver output (loaded last)."""
    A = {}
    for f in ('smiles_all.json', 'smiles_panel.json', 'manual_structures.json',
              'structure_corrections.json'):
        fp = _os.path.join(root, f)
        if _os.path.exists(fp):
            A.update({k: v for k, v in _json.load(open(fp)).items() if not k.startswith('_') and isinstance(v, str) and v})
    return A

def prepare(smiles, cas=None):
    """Return the molecule to audit, or None.

    Structures that RDKit will not sanitise (hypervalent halogens, dative
    bonds written with '|', metal centres) are parsed without sanitisation.
    Element membership needs no valence model, so excluding such substances
    would discard exactly the chemistry the audit is looking for.
    """
    if not smiles: return None
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        m = Chem.MolFromSmiles(smiles.replace("|", ""), sanitize=False)
        if m is None: return None
        try:
            m.UpdatePropertyCache(strict=False); Chem.FastFindRings(m)
        except Exception: pass
        return m
    if cas in FREE_BASE and "." in smiles:
        fr = Chem.GetMolFrags(m, asMols=True, sanitizeFrags=False)
        m = max(fr, key=lambda x: x.GetNumAtoms())
    return m

def feats(m):
    """(elements, functional groups).  Elements include hydrogen."""
    if m is None: return set(), set()
    try: mh = Chem.AddHs(m)
    except Exception: mh = m
    el = {a.GetSymbol() for a in mh.GetAtoms()}
    gr = set()
    for n, p in PAT:
        try:
            if p is not None and m.HasSubstructMatch(p): gr.add(n)
        except Exception: pass
    return el, gr
