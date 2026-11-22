"""Download ENSDF decay datasets (NuDat3) and IAEA relnsd CSVs into a snapshot
directory, so the audit itself runs offline and reproducibly.

NuDat3 serves each decay dataset as raw 80-column ENSDF records inside a <pre>
block; IAEA relnsd serves (possibly older) ENSDF as CSV with start/end levels per
radiation, which makes it an independent cross-check of our record parser.
"""

import datetime
import hashlib
import json
import os
import re
import urllib.parse
import urllib.request

NUDAT_URL = 'https://www.nndc.bnl.gov/nudat3/getdecaydataset.jsp'
IAEA_URL = 'https://www-nds.iaea.org/relnsd/v1/data'
USER_AGENT = 'Mozilla/5.0 (SandiaDecay ensdf_audit)'


def _get(url, timeout=60):
  req = urllib.request.Request(url, headers={'User-Agent': USER_AGENT})
  with urllib.request.urlopen(req, timeout=timeout) as resp:
    return resp.read()


def nudat_url(nucleus, dsid):
  return NUDAT_URL + '?' + urllib.parse.urlencode({'nucleus': nucleus, 'dsid': dsid})


def extract_ensdf_records(html_text):
  """Return the ENSDF records inside the page's <pre> block, one per line.

  Only the three entities HTML needs are decoded; ENSDF itself never uses '&'
  entities, but a col-77 '&' flag may arrive escaped.  Lines are right-padded to
  80 columns (NuDat strips trailing blanks) and are never otherwise trimmed.
  """
  m = re.search(r'<pre>(.*?)</pre>', html_text, re.S | re.I)
  if not m:
    raise ValueError('no <pre> block in NuDat page (dataset not found?)')
  body = m.group(1)
  body = body.replace('&lt;', '<').replace('&gt;', '>').replace('&amp;', '&')
  lines = []
  for ln in body.replace('\r', '').split('\n'):
    if not ln.strip():
      continue
    if len(ln) > 80:
      raise ValueError('ENSDF record longer than 80 columns: %r' % ln)
    lines.append(ln.ljust(80))
  if not lines:
    raise ValueError('empty <pre> block')
  return lines


def snapshot_name(nucleus, dsid):
  return '%s__%s.ens' % (nucleus, re.sub(r'[^A-Za-z0-9.]+', '_', dsid).strip('_'))


def iaea_name(nuc, rad_type):
  return 'iaea_%s_%s.csv' % (nuc, rad_type)


def fetch_all(config, snapdir, refresh=False, log=print):
  """Fetch every dataset in `config` that is missing (or all, with refresh)."""
  os.makedirs(snapdir, exist_ok=True)
  manifest_path = os.path.join(snapdir, 'MANIFEST.json')
  manifest = {}
  if os.path.exists(manifest_path):
    with open(manifest_path) as f:
      manifest = json.load(f)
  now = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')

  for tr in config['transitions']:
    if not tr.get('dsid'):
      continue
    name = snapshot_name(tr['nucleus'], tr['dsid'])
    path = os.path.join(snapdir, name)
    if refresh or not os.path.exists(path):
      url = nudat_url(tr['nucleus'], tr['dsid'])
      raw = _get(url)
      lines = extract_ensdf_records(raw.decode('latin-1'))
      ident = lines[0]
      # Identification record: NUCID cols 1-5, DSID cols 10-39.  NuDat spells
      # beta-minus "bM" in its dsid; the record spells it "B-".
      want = tr['dsid'].upper().replace('BM ', 'B- ')
      if not ident[9:39].strip().startswith(want.split(' (')[0]):
        raise ValueError('%s: identification record %r does not match dsid %r'
                         % (name, ident[:39], tr['dsid']))
      with open(path, 'w') as f:
        f.write('\n'.join(lines) + '\n')
      hist = next((l for l in lines if l[5:8] == '  H'), '')
      manifest[name] = {
        'url': url, 'fetched_utc': now,
        'sha256_raw': hashlib.sha256(raw).hexdigest(),
        'sha256_records': hashlib.sha256(('\n'.join(lines) + '\n').encode()).hexdigest(),
        'identification': ident.rstrip(),
        'history': hist[9:].rstrip(),
      }
      log('fetched %s (%d records)' % (name, len(lines)))

  iaea_nucs = sorted({tr['iaea'] for tr in config['transitions'] if tr.get('iaea')})
  for nuc in iaea_nucs:
    for rad in ('g', 'x'):
      name = iaea_name(nuc, rad)
      path = os.path.join(snapdir, name)
      if refresh or not os.path.exists(path):
        url = IAEA_URL + '?' + urllib.parse.urlencode(
          {'fields': 'decay_rads', 'nuclides': nuc, 'rad_types': rad})
        raw = _get(url)
        with open(path, 'wb') as f:
          f.write(raw)
        manifest[name] = {'url': url, 'fetched_utc': now,
                          'sha256_raw': hashlib.sha256(raw).hexdigest()}
        log('fetched %s (%d bytes)' % (name, len(raw)))

  with open(manifest_path, 'w') as f:
    json.dump(manifest, f, indent=1, sort_keys=True)
  return manifest
