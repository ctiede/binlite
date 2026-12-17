import re
from pathlib import Path
from importlib.resources import files

# References associated with accretion series datasets
# =============================================================================
DATASET_REFERENCES = {
    'dorazio21_prograde_lump'    : ('DorazioDuffell2021', 'DorazioDuffellTiede2024'),
    'dorazio21_prograde_nolump'  : ('DorazioDuffell2021', 'DorazioDuffellTiede2024'),
    'dorazio21_retrograde_beat'  : ('TiedeDorazio2024', 'DorazioDuffellTiede2024'),
    'dorazio21_retrograde_nobeat': ('TiedeDorazio2024', 'DorazioDuffellTiede2024'),
    'siwek23_prograde_lump'      : ('SiwekQdot2023', 'Davies2026'),
    'siwek23_prograde_nolump'    : ('SiwekQdot2023', 'Davies2026'),
}

# References associated with flux models
# =============================================================================
MODEL_REFERENCES = {
    'BinaryAlphaDisk': ('DorazioDuffellTiede2024', 'DorazioHaimanSchiminovich2015', 'DorazioDiStefano2018'),
}

# Functions to export a BibTex file with used references
# =============================================================================
def export_references(filename, *objects):
    """Export BibTeX references associated with one or more binlite objects [AccretionSeries, BinaryAlphaDisk]"""
    keys = []
    for obj in objects:
        keys.extend(obj.references)
    keys = list(dict.fromkeys(keys))
    entries = _bibtex_entries()
    missing = [key for key in keys if key not in entries]
    if missing:
        raise ValueError("Missing BibTeX entries: {}".format(', '.join(missing)))
    with Path(filename).open('w') as f:
        f.write('\n\n'.join(entries[key] for key in keys) + '\n')

def _bibtex_entries():
    """Read the packaged BibTeX database and return a dictionary of entries"""
    with files('binlite').joinpath('citations.bib').open('r') as f:
        bib = f.read()
    entries = {}
    pattern = r'@\w+\s*\{\s*([^,\s]+)\s*,'
    for match in re.finditer(pattern, bib):
        key = match.group(1)
        start = match.start()
        depth = 0
        for i in range(match.end() - 1, len(bib)):
            if bib[i] == '{' and (i == 0 or bib[i-1] != '\\'):
                depth += 1
            elif bib[i] == '}' and (i == 0 or bib[i-1] != '\\'):
                depth -= 1
                if depth == 0:
                    entries[key] = bib[start:i+1]
                    break
    return entries