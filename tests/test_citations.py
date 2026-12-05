# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

import re

import pytest

from nanoworks.citations import citation_keys, render_bibtex, write_citations


def test_qe_selection_is_specific():
    assert citation_keys(['nanoworks', 'ase', 'qe', 'pseudodojo']) == (
        'nanoworks2026', 'ase2017', 'qe2009', 'qe2017', 'pseudodojo2018')


def test_gpaw_and_ase_are_deduplicated():
    assert citation_keys(['gpaw', 'ase', 'gpaw']) == ('ase2017', 'gpaw2024')


def test_gpu_reference_is_conditional():
    assert 'qe2020' not in citation_keys(['qe'])
    assert citation_keys(['qe', 'qe-gpu']) == ('qe2009', 'qe2017', 'qe2020')


def test_phonopy_and_paw_are_separate_components():
    assert citation_keys(['jth', 'phonopy']) == (
        'jth2014', 'phonopy2023', 'phonopyimplementation2023')


def test_deterministic_rendering():
    assert render_bibtex(['qe', 'ase']) == render_bibtex(['ase', 'qe', 'qe'])


def test_verified_nanoworks_metadata():
    text = render_bibtex(['nanoworks'])
    assert 'doi = {10.1016/j.cocom.2026.e01362}' in text
    assert 'pages = {e01362}' in text
    assert 'B. Sarikavak-Lisesivdin and S. B. Lisesivdin' in text


def test_every_article_has_unique_doi_and_fields():
    text = render_bibtex(['nanoworks', 'ase', 'qe-gpu', 'gpaw',
                          'pseudodojo', 'jth', 'phonopy'])
    entries = text.strip().split('\n\n')
    dois = re.findall(r'doi = \{([^}]+)\}', text)
    assert len(entries) == len(dois) == len(set(dois)) == 10
    for entry in entries:
        for field in ('author', 'title', 'journal', 'volume', 'pages', 'year', 'doi'):
            assert f'  {field} = {{' in entry
        assert entry.count('{') == entry.count('}')


def test_empty_selection_does_not_invent_references():
    assert render_bibtex([]) == ''


def test_unknown_selection_preserves_existing_output(tmp_path):
    path = tmp_path / 'Citations.bib'
    path.write_text('existing', encoding='utf-8')
    with pytest.raises(ValueError, match='Unknown citation component'):
        write_citations(tmp_path, ['qe', 'unknown-model'])
    assert path.read_text(encoding='utf-8') == 'existing'


def test_write_utf8(tmp_path):
    path = write_citations(tmp_path, ['ase', 'gpaw'])
    assert path == tmp_path / 'Citations.bib'
    assert path.read_text(encoding='utf-8') == render_bibtex(['gpaw', 'ase'])
    assert 'Schiøtz' in path.read_text(encoding='utf-8')


@pytest.mark.parametrize('component,keys', [
    ('xc-pbe', ('pbe1996',)),
    ('xc-pw92', ('pw1992',)),
    ('xc-pz81', ('pz1981',)),
    ('xc-pbesol', ('pbe1996', 'pbesol2008')),
    ('xc-hse03', ('pbe1996', 'hse2003')),
    ('xc-hse06', ('pbe1996', 'hse2003', 'hse2006')),
    ('xc-pbe0', ('pbe1996', 'pbe01999')),
    ('method-dfpt', ('dfpt2001',)),
    ('method-d3', ('d32010',)),
    ('method-dft-u', ('dudarev1998',)),
    ('thermo_pw', ('dalcorso2016',)),
])
def test_method_selection(component, keys):
    assert citation_keys([component]) == keys


def test_hybrid_references_deduplicate_underlying_pbe():
    assert citation_keys(['xc-pbe', 'xc-hse06', 'xc-pbe0']) == (
        'pbe1996', 'hse2003', 'hse2006', 'pbe01999')


def test_ambiguous_lda_not_guessed():
    with pytest.raises(ValueError, match='Unknown citation component'):
        citation_keys(['xc-lda'])


def test_registry_and_preferred_citation_agree():
    from pathlib import Path

    yaml = pytest.importorskip('yaml')
    path = Path(__file__).resolve().parents[1] / 'CITATION.cff'
    cff = yaml.safe_load(path.read_text(encoding='utf-8'))
    assert cff['cff-version'] == '1.2.0'
    assert cff['type'] == 'software'
    assert cff['license'] == 'MIT'
    preferred = cff['preferred-citation']
    assert preferred['type'] == 'article'
    bibtex = render_bibtex(['nanoworks'])
    for field, value in [('doi', preferred['doi']), ('journal', preferred['journal']),
                         ('volume', preferred['volume']), ('year', preferred['year']),
                         ('pages', preferred['start'])]:
        assert f'{field} = {{{value}}}' in bibtex
    assert [author['family-names'] for author in preferred['authors']] == [
        'Sarikavak-Lisesivdin', 'Lisesivdin']

def test_thermo_pw_and_hubbard_history(tmp_path):
    from nanoworks.citations import append_citations

    path = append_citations(tmp_path, 'dftsolve (QE)', ['elastic'],
                            ['thermo_pw', 'method-dft-u', 'method-dft-u'])
    history = path.read_text(encoding='utf-8')
    assert history.count('10.1103/PhysRevB.57.1505') == 1
    assert history.count('10.1088/0953-8984/28/7/075401') == 1
    assert history.count('https://dalcorso.github.io/thermo_pw/') == 1
    other = append_citations(tmp_path, 'dftsolve (QE)', ['ground'], ['qe'])
    assert other.read_text(encoding='utf-8').count('https://dalcorso.github.io/thermo_pw/') == 1
