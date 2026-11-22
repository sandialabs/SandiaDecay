"""Write the audit as TSV tables plus a Markdown summary."""

import os
from collections import Counter

from . import chain, compare


def _fmt(v, f='%.4g'):
  return (f % v) if v is not None else ''


def line_rows(classifier):
  out = []
  for c in classifier.cs:
    for row, r in zip(c.table(), c.rows):
      row['class'] = r.cls
      row['tags'] = ','.join(sorted(r.tags))
      row['note'] = r.note
      row['chain_lib'] = _fmt(getattr(r, 'chain_lib', None))
      row['chain_ens'] = _fmt(getattr(r, 'chain_ens', None))
      out.append(row)
  return out


def transition_rows(classifier, lib):
  out = []
  for c in classifier.cs:
    cnt = Counter(r.cls for r in c.rows)
    out.append({
      'transition': '%s->%s %s' % (c.tr.parent, c.tr.child, c.tr.mode), 'br': c.tr.br,
      'evaluation': c.ds.citation, 'NR': c.ds.NR, 'lib_gammas': len(c.tr.gammas),
      'ens_gammas': len(c.scheme.all()), 'norm_factor': _fmt(c.norm, '%.4f'),
      'dangling_coinc_refs': sum(c.tr.dangling_refs().values()),
      'classes': ' '.join('%s=%d' % kv for kv in sorted(cnt.items())),
    })
  return out


def cluster_rows(lib, comparisons, config, age_s, fwhm, min_yield=1e-6):
  excl = {(x['parent'], x['child'], x['mode']): x['energies'] for x in config.get('ensdf_exclude', [])}
  rows = chain.compare_yields(lib, comparisons, config['root'], age_s, fwhm, 1.0, excl, min_yield)
  for r in rows:
    r['centroid'] = '%.2f' % r['centroid']
    r['ratio'] = '%.4f' % r['ratio'] if r['ratio'] != float('inf') else 'inf'
    r['lib'] = '%.4g' % r['lib']
    r['ens'] = '%.4g' % r['ens']
  return rows


def write(outdir, classifier, lib, config, ages=(20.0,), fwhm_models=('hpge', 'czt')):
  os.makedirs(outdir, exist_ok=True)
  compare.write_tsv(os.path.join(outdir, 'lines.tsv'), line_rows(classifier))
  compare.write_tsv(os.path.join(outdir, 'transitions.tsv'), transition_rows(classifier, lib))
  fw = {'hpge': chain.hpge_fwhm, 'czt': chain.czt_fwhm}
  for age in ages:
    for m in fwhm_models:
      rows = cluster_rows(lib, classifier.cs, config, age * chain.YEAR, fw[m])
      compare.write_tsv(os.path.join(outdir, 'chain_%gy_%s.tsv' % (age, m)), rows)
  return outdir
