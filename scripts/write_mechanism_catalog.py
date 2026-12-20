"""Write pantera/mechanisms/CATALOG.md, which the Mechanisms docs page includes."""
from pathlib import Path

from pantera.mechanism_tools import mechanism_catalog_markdown

CATALOG = Path(__file__).resolve().parent.parent / 'pantera' / 'mechanisms' / 'CATALOG.md'

if __name__ == '__main__':
    CATALOG.write_text(mechanism_catalog_markdown())
    print(f"wrote {CATALOG}")
