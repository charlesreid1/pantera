from pathlib import Path

import cantera as ct
from cantera import yaml2ck

import pantera as pt
from pantera.mechanism_tools import mechanism_catalog_markdown

H2_SPECIES = ['H2', 'O2', 'H2O', 'H', 'O', 'OH', 'HO2', 'H2O2', 'N2', 'AR']
CATALOG = Path(__file__).resolve().parent.parent / 'pantera' / 'mechanisms' / 'CATALOG.md'


def test_list_mechanisms():
    mechs = {m['file']: m for m in pt.list_mechanisms()}
    sd = mechs['SanDiego.yaml']['phases'][0]
    assert sd['name'] == 'gas'
    assert sd['n_species'] == 50 and sd['n_reactions'] == 244
    assert 'complete' in [p['name'] for p in mechs['equilibrium.yaml']['phases']]


def test_mechanism_catalog_is_current():
    assert CATALOG.read_text() == mechanism_catalog_markdown(), (
        "COMMIT BLOCKED: pantera/mechanisms/CATALOG.md is out of date with the YAML files "
        "in pantera/mechanisms/, so the Mechanisms docs page shows stale facts.\n"
        "Fix, from the repository root:\n"
        "    python scripts/write_mechanism_catalog.py\n"
        "Then commit pantera/mechanisms/CATALOG.md with the mechanism change and rerun pytest.")


def test_subset_mechanism_matches_full_mechanism():
    """Hydrogen ignition on a 10-species slice of San Diego matches the full mechanism."""
    sub = pt.subset_mechanism('SanDiego.yaml', H2_SPECIES)
    assert sub.n_species == 10
    assert all(set(r.reactants) | set(r.products) <= set(H2_SPECIES) for r in sub.reactions())

    temps = []
    for g in (sub, ct.Solution('SanDiego.yaml')):
        g.TPX = 1000.0, ct.one_atm, "H2:2, O2:1, N2:4"
        r = ct.IdealGasReactor(g)
        ct.ReactorNet([r]).advance(3.0e-4)
        temps.append(r.T)
    assert abs(temps[0] - temps[1]) < 0.01


def test_import_chemkin_round_trip(tmp_path):
    """A Chemkin file written by yaml2ck imports and loads by name."""
    g = pt.subset_mechanism('SanDiego.yaml', H2_SPECIES)
    inp, thermo, tran = tmp_path / 'h2.inp', tmp_path / 'h2-thermo.dat', tmp_path / 'h2-tran.dat'
    yaml2ck.convert(g, mechanism_path=inp, thermo_path=thermo, transport_path=tran)

    out = pt.import_chemkin(inp, thermo=thermo, transport=tran, name='h2-roundtrip',
                            directory=tmp_path / 'user')
    assert out == tmp_path / 'user' / 'h2-roundtrip.yaml'
    h = ct.Solution('h2-roundtrip.yaml')
    assert h.n_species == 10 and h.n_reactions == g.n_reactions
