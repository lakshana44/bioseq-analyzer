"""Retrieve FASTA sequences from public NCBI and UniProt services."""
import re
import os
from io import StringIO
import requests
from Bio import SeqIO


class DatabaseError(RuntimeError):
    """A remote sequence could not be retrieved."""


def validate_accession(accession):
    accession = str(accession).strip().upper()
    if not re.fullmatch(r'[A-Z0-9][A-Z0-9_.-]{0,39}', accession):
        raise ValueError('Enter a single valid accession ID.')
    return accession


def _fetch(url, params=None):
    try:
        response = requests.get(url, params=params, timeout=(5, 25),
                                headers={'User-Agent': 'BioSeqAnalyzer/1.0'})
        response.raise_for_status()
    except requests.RequestException as exc:
        raise DatabaseError(f'Sequence retrieval failed: {exc}') from exc
    fasta = response.text.strip()
    if not fasta.startswith('>'):
        raise DatabaseError('The database did not return FASTA data.')
    records = list(SeqIO.parse(StringIO(fasta), 'fasta'))
    if not records or any(not record.seq for record in records):
        raise DatabaseError('No usable sequence was returned.')
    return fasta


def fetch_ncbi(accession, database='nuccore', email=None):
    """Return FASTA text for an NCBI nucleotide or protein accession."""
    accession = validate_accession(accession)
    database = {'nucleotide': 'nuccore', 'protein': 'protein',
                'nuccore': 'nuccore'}.get(database)
    if database is None:
        raise ValueError('Choose nucleotide or protein database.')
    params = {'db': database, 'id': accession, 'rettype': 'fasta',
              'retmode': 'text', 'tool': 'BioSeqAnalyzer'}
    email = email or os.getenv('NCBI_EMAIL')
    if email:
        params['email'] = email
    return _fetch('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi', params)


def fetch_uniprot(accession):
    """Return FASTA text for a UniProt protein accession."""
    accession = validate_accession(accession)
    return _fetch(f'https://rest.uniprot.org/uniprotkb/{accession}.fasta')


def fetch_sequence(source, accession, database='nuccore', email=None):
    """Unified retrieval interface; returns FASTA text."""
    source = source.strip().lower()
    if source == 'ncbi':
        return fetch_ncbi(accession, database, email)
    if source == 'uniprot':
        return fetch_uniprot(accession)
    raise ValueError('Choose NCBI or UniProt.')
