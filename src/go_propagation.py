"""Propagacja adnotacji GO w górę ontologii (is_a + part_of).

Moduł parsujący i weryfikujący korzysta tylko z biblioteki standardowej, aby
scripts/verify_dataset.py mógł go użyć bez instalowania pakietów.
"""
from pathlib import Path
from collections import defaultdict, Counter
from functools import lru_cache
import csv
import gzip
import hashlib
import json

# GAF zbudowano na GO 2026-07-26 (nagłówek !go-version). Pełne wydanie GO
# z archiwum 2026-08-05 zawiera właśnie tę wersję ontologii (data-version),
# co jest sprawdzane po pobraniu.
GAF_GO_VERSION = '2026-07-26'
GO_RELEASE = '2026-08-05'
GO_URLS = [f'https://release.geneontology.org/{GO_RELEASE}/ontology/go-basic.obo',
           f'http://purl.obolibrary.org/obo/go/releases/{GO_RELEASE}/go-basic.obo']
OBO_PATH = 'data/raw/ontology/go-basic.obo.gz'
# regulates / positively_regulates / negatively_regulates celowo pomijamy:
# "regulacja X" nie implikuje "X". go-basic gwarantuje brak krawędzi między aspektami.
PROPAGATED_RELATIONS = ('is_a', 'part_of')
ROOTS = {'GO:0003674': 'F', 'GO:0008150': 'P', 'GO:0005575': 'C'}
NAMESPACE_TO_ASPECT = {'molecular_function': 'F', 'biological_process': 'P', 'cellular_component': 'C'}
SPLITS = ('train', 'eval', 'test')


def download_obo(root):
    """Pobiera go-basic.obo z wydania GO_RELEASE i zapisuje skompresowane z metadanymi."""
    from .data_loading import session, cached, save_metadata
    path = Path(root) / OBO_PATH
    if cached(path):
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    last_error = None
    with session() as s:
        for url in GO_URLS:
            try:
                r = s.get(url, timeout=(30, 300))
                r.raise_for_status()
                break
            except Exception as error:  # próbujemy kolejnego lustra
                last_error = error
        else:
            raise RuntimeError(f'Nie udało się pobrać go-basic.obo: {last_error}')
    text = r.content
    header = Go.read_header(text.decode('utf-8').splitlines())
    if header.get('data-version', '').rpartition('/')[2] != GAF_GO_VERSION:
        raise ValueError(f'Oczekiwano ontologii GO {GAF_GO_VERSION} (jak w GAF), otrzymano {header.get("data-version")}')
    part = Path(str(path) + '.part')
    # mtime=0: identyczne bajty archiwum przy każdym pobraniu.
    with part.open('wb') as raw, gzip.GzipFile(fileobj=raw, mode='wb', mtime=0, filename='') as f:
        f.write(text)
    part.replace(path)
    save_metadata(path, {'source_url': url, 'resolved_url': r.url, 'go_release': GO_RELEASE,
                         'gaf_go_version': GAF_GO_VERSION,
                         'obo_header': header, 'uncompressed_sha256': hashlib.sha256(text).hexdigest(),
                         'uncompressed_bytes': len(text)})
    return path


class Go:
    """Graf GO z go-basic.obo: rodzice, aspekty, alt_id i terminy przestarzałe."""

    def __init__(self, path):
        opener = gzip.open if str(path).endswith('.gz') else open
        with opener(path, 'rt', encoding='utf-8') as f:
            lines = f.read().splitlines()
        self.header = self.read_header(lines)
        self.parents = defaultdict(set)
        self.aspect, self.name, self.alt, self.replaced, self.consider = {}, {}, {}, {}, {}
        self.obsolete = set()
        term = None
        for line in lines:
            line = line.strip()
            if line.startswith('['):
                term = {} if line == '[Term]' else None
                continue
            if term is None or ': ' not in line:
                continue
            key, value = line.split(': ', 1)
            value = value.split(' ! ')[0].strip()
            if key == 'id':
                term['id'] = tid = value
            elif 'id' not in term:
                continue
            elif key == 'name':
                self.name[tid] = value
            elif key == 'namespace':
                self.aspect[tid] = NAMESPACE_TO_ASPECT[value]
            elif key == 'alt_id':
                self.alt[value] = tid
            elif key == 'is_obsolete' and value == 'true':
                self.obsolete.add(tid)
            elif key == 'replaced_by':
                self.replaced[tid] = value
            elif key == 'consider':
                self.consider.setdefault(tid, []).append(value)
            elif key == 'is_a':
                self.parents[tid].add(value)
            elif key == 'relationship':
                relation, target = value.split()[:2]
                if relation in PROPAGATED_RELATIONS:
                    self.parents[tid].add(target)
        self.ancestors = lru_cache(maxsize=None)(self._ancestors)

    @staticmethod
    def read_header(lines):
        header = {}
        for line in lines:
            if not line.strip() or line.startswith('['):
                break
            key, _, value = line.partition(': ')
            header.setdefault(key, value)
        return header

    def _ancestors(self, term):
        """Termin wraz ze wszystkimi przodkami (domknięcie przechodnie)."""
        result = {term}
        for parent in self.parents.get(term, ()):
            result |= self.ancestors(parent)
        return frozenset(result)

    def normalize(self, term):
        """Zwraca (aktualny_id, powód zmiany) albo (None, powód) dla terminu do usunięcia."""
        if term in self.alt:
            return self.alt[term], 'alt_id'
        if term in self.obsolete:
            # replaced_by jest jednoznaczne; "consider" wymaga decyzji kuratora, więc go nie używamy.
            target = self.replaced.get(term)
            return (target, 'replaced_by') if target and target not in self.obsolete else (None, 'obsolete')
        if term not in self.aspect:
            return None, 'unknown'
        return term, ''


def read_tsv(path):
    with Path(path).open(newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write_tsv(path, header, rows):
    with Path(path).open('w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def propagate_labels(root, min_train_proteins=1):
    """Czyta data/processed/labels.tsv (bezpośrednie etykiety po filtrze dowodów)
    i zapisuje etykiety domknięte w górę ontologii oraz słownik klas z train.

    Korzenie MF/BP/CC są usuwane: po propagacji ma je każde białko z adnotacją
    w danym aspekcie, więc nie niosą informacji. Podział train/eval/test nie
    zmienia się: propagacja działa wyłącznie w obrębie jednego białka.
    """
    root = Path(root)
    go = Go(root / OBO_PATH)
    direct = read_tsv(root / 'data/processed/labels.tsv')
    split_of, direct_terms, changes = {}, defaultdict(set), Counter()
    remapped = []
    for row in direct:
        pid, split = row['protein_id'], row['split']
        if split_of.setdefault(pid, split) != split:
            raise ValueError(f'Białko {pid} w kilku zbiorach')
        term, reason = go.normalize(row['go_id'])
        changes[reason or 'unchanged'] += 1
        if reason:
            remapped.append((pid, row['go_id'], term or '', reason))
        if term:
            direct_terms[pid].add(term)
    rows, per_protein = [], {}
    for pid in sorted(split_of):
        closure = set().union(*(go.ancestors(t) for t in direct_terms[pid])) if direct_terms[pid] else set()
        closure -= ROOTS.keys()
        per_protein[pid] = closure
        for term in sorted(closure):
            rows.append((pid, term, go.aspect[term], split_of[pid], int(term in direct_terms[pid])))
    processed = root / 'data/processed'
    write_tsv(processed / 'labels_propagated.tsv', ['protein_id', 'go_id', 'aspect', 'split', 'direct'], rows)
    write_tsv(root / 'reports/go_term_remapping.tsv', ['protein_id', 'original_go_id', 'new_go_id', 'reason'], remapped)

    train_counts = Counter(r[1] for r in rows if r[3] == 'train')
    vocabulary = sorted(t for t, n in train_counts.items() if n >= min_train_proteins)
    write_tsv(processed / 'train_label_vocabulary_propagated.tsv',
              ['go_id', 'label_index', 'aspect', 'n_train_proteins', 'name'],
              [(t, i, go.aspect[t], train_counts[t], go.name.get(t, '')) for i, t in enumerate(vocabulary)])

    direct_pairs = Counter(row['split'] for row in direct)
    propagated_pairs = Counter(r[3] for r in rows)
    aspect_terms = Counter(go.aspect[t] for t in vocabulary)
    thresholds = {str(k): {a: sum(1 for t, n in train_counts.items() if n >= k and go.aspect[t] == a) for a in 'FPC'}
                  for k in (1, 5, 10, 20, 50)}
    summary = {
        'go_release': go.header.get('data-version'),
        'relations_propagated': list(PROPAGATED_RELATIONS),
        'roots_removed': sorted(ROOTS),
        'input_label_pairs': len(direct),
        'direct_term_normalization': dict(changes),
        'direct_pairs_by_split': {s: direct_pairs[s] for s in SPLITS},
        'propagated_pairs_by_split': {s: propagated_pairs[s] for s in SPLITS},
        'propagated_pairs_total': len(rows),
        'mean_labels_per_protein_direct': round(len(direct) / len(split_of), 2),
        'mean_labels_per_protein_propagated': round(len(rows) / len(split_of), 2),
        'unique_terms_direct': len(set().union(*direct_terms.values())),
        'unique_terms_propagated': len({r[1] for r in rows}),
        'min_train_proteins': min_train_proteins,
        'vocabulary_size_by_aspect': {a: aspect_terms[a] for a in 'FPC'},
        'vocabulary_size_by_min_train_proteins': thresholds,
        'unseen_in_train': {s: len({r[1] for r in rows if r[3] == s} - set(vocabulary)) for s in ('eval', 'test')},
    }
    (root / 'reports/propagation_summary.json').write_text(json.dumps(summary, indent=2) + '\n', newline='\n')
    return summary


def verify_propagation(root):
    """Sprawdza, że labels_propagated.tsv jest dokładnie domknięciem labels.tsv."""
    root = Path(root)
    go = Go(root / OBO_PATH)
    direct, split_of = defaultdict(set), {}
    for row in read_tsv(root / 'data/processed/labels.tsv'):
        term, _ = go.normalize(row['go_id'])
        split_of[row['protein_id']] = row['split']
        if term:
            direct[row['protein_id']].add(term)
    actual, flagged = defaultdict(set), defaultdict(set)
    for row in read_tsv(root / 'data/processed/labels_propagated.tsv'):
        pid, term = row['protein_id'], row['go_id']
        if row['split'] != split_of.get(pid):
            raise ValueError(f'Propagowana etykieta w złym zbiorze: {pid}')
        if row['aspect'] != go.aspect.get(term):
            raise ValueError(f'Zły aspekt dla {term}')
        actual[pid].add(term)
        if row['direct'] == '1':
            flagged[pid].add(term)
    for pid in split_of:
        expected = set().union(*(go.ancestors(t) for t in direct[pid])) - ROOTS.keys() if direct[pid] else set()
        if actual[pid] != expected:
            raise ValueError(f'Etykiety {pid} nie są domknięte w górę ontologii')
        if flagged[pid] != direct[pid] - ROOTS.keys():
            raise ValueError(f'Zła kolumna direct dla {pid}')
        # Spójność: każdy rodzic (is_a/part_of) etykiety też jest etykietą.
        for term in actual[pid]:
            if not (go.parents.get(term, set()) - ROOTS.keys()) <= actual[pid]:
                raise ValueError(f'{pid}: brak rodzica dla {term}')
    train = Counter(t for pid, ts in actual.items() if split_of[pid] == 'train' for t in ts)
    vocab = read_tsv(root / 'data/processed/train_label_vocabulary_propagated.tsv')
    k = json.loads((root / 'reports/propagation_summary.json').read_text())['min_train_proteins']
    if {r['go_id'] for r in vocab} != {t for t, n in train.items() if n >= k}:
        raise ValueError('Słownik propagowany nie odpowiada etykietom train')
    if any(int(r['n_train_proteins']) != train[r['go_id']] for r in vocab):
        raise ValueError('Złe liczności w słowniku propagowanym')
    return {'proteins': len(split_of), 'propagated_pairs': sum(map(len, actual.values())), 'vocabulary': len(vocab)}


PROPAGATION_OUTPUTS = [OBO_PATH, OBO_PATH + '.metadata.json', 'data/processed/labels_propagated.tsv',
                       'data/processed/train_label_vocabulary_propagated.tsv']


def refresh_manifest(root):
    """Dopisuje do reports/dataset_manifest.json tylko pliki tego kroku.

    Pozostałych sum nie przeliczamy: na Windows git może zamienić końce linii
    w plikach FASTA na CRLF, co zmieniłoby ich SHA256 względem migawki."""
    from .data_loading import sha256
    root = Path(root)
    path = root / 'reports/dataset_manifest.json'
    manifest = json.loads(path.read_text())
    manifest.update({name: sha256(root / name) for name in PROPAGATION_OUTPUTS})
    manifest = dict(sorted(manifest.items()))
    with path.open('w', newline='\n') as f:
        f.write(json.dumps(manifest, indent=2))
    return manifest
