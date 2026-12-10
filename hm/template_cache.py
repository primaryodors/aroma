"""Fetch experimental structures into the local PDB template cache."""

from http.client import HTTPException
from io import StringIO
from pathlib import Path
import re
import sys
from tempfile import NamedTemporaryFile
from urllib.error import HTTPError
from urllib.request import Request, urlopen


def download(accession, extension):
    url = f'https://files.rcsb.org/download/{accession}.{extension}'
    request = Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    with urlopen(request, timeout=10) as response:
        return response.read().decode('utf-8')


def pdb_from_cif(accession, cif):
    from Bio.PDB import MMCIFParser, PDBIO, Select
    from Bio.PDB.PDBExceptions import PDBException

    class TemplateResidues(Select):
        def accept_residue(self, residue):
            # Legacy PDB has three columns for component IDs. Longer ligand IDs shift the coordinates.
            return len(residue.resname) <= 3

    try:
        structure = MMCIFParser(QUIET=True).get_structure(accession, StringIO(cif))
        writer = PDBIO()
        writer.set_structure(structure)
        output = StringIO()
        writer.save(output, select=TemplateResidues())
    except (PDBException, KeyError, ValueError) as exc:
        raise OSError(f'Could not convert {accession} from mmCIF to PDB: {exc}') from exc
    return output.getvalue()


def cached_template(folder, identifier):
    path = folder / f'{identifier}.pdb'
    if path.is_file():
        return path
    if not re.fullmatch(r'[0-9A-Za-z]{4}', identifier):
        raise FileNotFoundError(f'Experimental template is missing: {path}')

    accession = identifier.upper()
    print(f'Template missing. Downloading {accession} from RCSB...', file=sys.stderr)
    try:
        try:
            coordinates = download(accession, 'pdb')
        except HTTPError as exc:
            if exc.code not in (404, 410):
                raise
            coordinates = pdb_from_cif(accession, download(accession, 'cif'))
    except (OSError, HTTPException, UnicodeError) as exc:
        raise OSError(f'RCSB download failed for {accession}: {exc}') from exc

    records = coordinates.splitlines()
    if not any(line.startswith('ATOM  ') and line[12:16].strip() == 'CA' for line in records):
        raise OSError(f'RCSB returned no protein CA atoms for {accession}')
    if accession == '5CXV':
        # Keep the alignment builder's existing deletion of the fusion segment.
        records = [line for line in records if not (
            line.startswith('ATOM  ') and line[21:22] == 'A'
            and line[22:26].strip().isdigit() and 1000 <= int(line[22:26]) <= 1200)]
        coordinates = '\n'.join(records) + '\n'

    folder.mkdir(parents=True, exist_ok=True)
    output = NamedTemporaryFile(mode='w', encoding='utf-8', dir=folder, delete=False)
    staged = Path(output.name)
    try:
        with output:
            output.write(coordinates)
        staged.replace(path)
    finally:
        staged.unlink(missing_ok=True)
    return path
