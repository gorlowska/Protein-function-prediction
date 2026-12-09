"""Run emapper.py with a fix for --excluded_taxa / --target_taxa (eggNOG-mapper 2.1.x).

eggNOG-mapper expands every given taxon to its NCBI descendants but leaves out the
taxon itself. Proteomes in the eggNOG database are stored under species IDs (e.g.
4932.YAL001C for S. cerevisiae), so `--excluded_taxa 4932` removed only strains and
no ortholog at all. This wrapper adds the given taxa back to the expanded set, then
runs emapper.py unchanged with the same arguments.

    python scripts/emapper_patched.py <emapper arguments...>   (with the eggnog env's python)
"""
import runpy
import shutil
import sys

from eggnogmapper.annotation import annotator

_original = annotator.normalize_target_taxa


def normalize_target_taxa(target_taxa, ncbi):
    expanded = _original(target_taxa, ncbi)
    for taxon in target_taxa:
        try:
            expanded.add(int(taxon))
        except ValueError:                      # a taxon name: resolve it like the original does
            expanded.add(ncbi.get_name_translator([taxon])[taxon][0])
    return expanded


annotator.normalize_target_taxa = normalize_target_taxa
emapper = shutil.which("emapper.py")
sys.argv = [emapper, *sys.argv[1:]]
runpy.run_path(emapper, run_name="__main__")
