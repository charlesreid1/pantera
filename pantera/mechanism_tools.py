"""
Mechanism helpers: list the bundled mechanisms, import Chemkin files,
and build a mechanism from a subset of species.
"""
import os
from importlib.resources import files
from pathlib import Path

import cantera as ct
from cantera import ck2yaml

MECHANISM_DIR = Path(str(files('pantera').joinpath('mechanisms')))
USER_MECHANISM_DIR = Path(os.environ.get('PANTERA_MECHANISM_DIR',
                                         Path.home() / '.pantera' / 'mechanisms'))


def _phase_names(path):
    from ruamel.yaml import YAML
    with open(path) as f:
        return [p['name'] for p in YAML(typ='safe').load(f)['phases']]


def list_mechanisms(directory=MECHANISM_DIR):
    """
    Return one dict per YAML file in ``directory`` (the bundled
    mechanisms by default), with the file name and, for each phase, its
    name, element list, species count, and reaction count.
    """
    out = []
    for path in sorted(Path(directory).glob('*.yaml')):
        phases = []
        for name in _phase_names(path):
            g = ct.Solution(str(path), name)
            phases.append(dict(name=name, elements=g.element_names,
                               n_species=g.n_species, n_reactions=g.n_reactions))
        out.append(dict(file=path.name, phases=phases))
    return out


def mechanism_catalog_markdown():
    """Markdown list of the bundled mechanisms, for the Mechanisms docs page."""
    lines = []
    for m in list_mechanisms():
        lines.append(f"- `{m['file']}`")
        for p in m['phases']:
            lines.append(f"    - phase `{p['name']}`: {p['n_species']} species, "
                         f"{p['n_reactions']} reactions, elements {', '.join(p['elements'])}")
    return "\n".join(lines) + "\n"


def import_chemkin(inp, thermo=None, transport=None, name=None, directory=None, permissive=False):
    """
    Convert a Chemkin mechanism to Cantera YAML with ``ck2yaml``, write it
    to the per-user mechanism directory (``~/.pantera/mechanisms``, or
    ``$PANTERA_MECHANISM_DIR``), and add that directory to Cantera's search
    path. Pantera adds the directory on every import, so the mechanism
    loads by name, ``ct.Solution(name + '.yaml')``, in later sessions.
    With ``permissive=True``, ck2yaml keeps the first of repeated thermo or
    transport entries, as Chemkin does, in place of raising an error.
    Return the path of the YAML file.
    """
    directory = Path(directory or USER_MECHANISM_DIR)
    directory.mkdir(parents=True, exist_ok=True)
    name = name or Path(inp).stem
    out = directory / f"{name}.yaml"
    ck2yaml.convert(input_file=str(inp), thermo_file=thermo and str(thermo),
                    transport_file=transport and str(transport), out_name=str(out),
                    quiet=True, permissive=permissive)
    ct.add_directory(str(directory))
    return out


def subset_mechanism(mechanism, species, phase=''):
    """
    Return a ``cantera.Solution`` holding only ``species`` from
    ``mechanism`` and the reactions whose reactants, products, and explicit
    third body are all in ``species``. Third-body efficiencies for dropped
    species are ignored.
    """
    full = ct.Solution(mechanism, phase)
    keep = set(species)
    sp = [full.species(s) for s in species]
    rxns = []
    for r in full.reactions():
        names = set(r.reactants) | set(r.products)
        if r.third_body is not None and r.third_body.name != 'M':
            names.add(r.third_body.name)
        if names <= keep:
            if r.third_body is not None and r.third_body.efficiencies:
                r.third_body.efficiencies = {k: v for k, v in r.third_body.efficiencies.items()
                                             if k in keep}
            rxns.append(r)
    return ct.Solution(thermo=full.thermo_model, kinetics=full.kinetics_model,
                       transport_model=full.transport_model, species=sp, reactions=rxns,
                       name=full.name)
