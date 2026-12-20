# Installation

Pantera targets Python 3.9+ and Cantera 3.0+.

## Dependencies

- `cantera >= 3.0`
- `numpy >= 1.20`

## Installing

Install Pantera from a clone of the repository with pip:

```bash
git clone https://git.charlesreid1.com/charlesreid1/pantera.git
cd pantera
pip install -e .
```

Then import Pantera:

```python
import pantera as pt
```

Pantera imports Cantera as `ct` internally. When you use both libraries together, import both:

```python
import cantera as ct
import pantera as pt
```

## Optional extras

- `pip install -e '.[test]'` installs pytest. Run the test suite with `pytest` from the repository root.
- `pip install -e '.[docs]'` installs Zensical and mkdocstrings. Build this documentation site with `python scripts/write_mechanism_catalog.py` and then `zensical build`, which writes the site to `site/`.
