"""Retrieve every specimen in the public HCV HVR1 deposit and align them."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re
import urllib.request
from .public_data import RECORD,prepare,parse_frequency_fasta
from .sequence import ALPHABET,read_fasta


def fetch_all(folder):
    metadata=json.load(urllib.request.urlopen(RECORD,timeout=60))
    files=sorted(metadata['files'],key=lambda f:(int(re.match(r'\d+',f['key'])[0]),f['key']))
    if any(not f['key'].lower().endswith(('.fas','.fasta')) for f in files):
        raise ValueError('unexpected non-FASTA source file')
    ids=[f['key'].split()[0] for f in files]
    if len(ids)!=len(set(ids)):
        raise ValueError('specimen file IDs are not unique')
    folder.mkdir(parents=True,exist_ok=True)
    (folder/'raw').mkdir(exist_ok=True)
    def download(item):
        source_id=item['key'].split()[0]
        local=f'raw/{source_id}.fasta'
        path=folder/local
        body=path.read_bytes() if path.exists() else None
        if body is None or 'md5:'+hashlib.md5(body).hexdigest()!=item['checksum']:
            body=urllib.request.urlopen(item['links']['self'],timeout=60).read()
        if 'md5:'+hashlib.md5(body).hexdigest()!=item['checksum']:
            raise ValueError('source checksum mismatch')
        path.write_bytes(body)
        return {'sample_id':source_id,'original_filename':item['key'],'local_filename':local,
                'url':item['links']['self'],'md5':item['checksum'],
                'sha256':hashlib.sha256(body).hexdigest(),'bytes':len(body),
                'fasta_header_records':sum(line.startswith(b'>') for line in body.splitlines()),
                'sequence_entries':max(1,sum(line.startswith(b'>') for line in body.splitlines()))}
    with ThreadPoolExecutor(max_workers=8) as pool:
        manifest=list(pool.map(download,files))
    provenance={'record':'https://zenodo.org/records/3266795','doi':'10.5281/zenodo.3266795',
                'license':'CC-BY-4.0','creator':'Kamila Caraballo Cortes',
                'selection':'All FASTA files in the source deposit, including the .fas file. Numeric prefix then filename order; no specimen or variant subsampling.',
                'specimen_files':len(manifest),'fasta_header_records':sum(f['fasta_header_records'] for f in manifest),
                'sequence_entries':sum(f['sequence_entries'] for f in manifest),
                'source_bytes':sum(f['bytes'] for f in manifest),'files':manifest}
    (folder/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    print(json.dumps({k:provenance[k] for k in ['specimen_files','fasta_header_records','sequence_entries','source_bytes']},indent=2),flush=True)


def parse_all_source(path):
    """Explicit exceptions for the full public deposit; raw bytes unchanged."""
    text=path.read_text().strip()
    if not text.startswith('>'):
        if path.stem not in {'27GR','34GR'} or '>' in text:
            raise ValueError('unexpected headerless source')
        seq=''.join(text.split()).upper()
        if not seq or set(seq)-set(ALPHABET):
            raise ValueError('invalid headerless sequence')
        return [('headerless_single_sequence',seq,100.0)]
    if path.stem=='94GR':
        records=read_fasta(path)
        rows=[]
        for line in text.splitlines():
            if not line.startswith('>'):continue
            name=line[1:].split()[0]
            match=re.search(r'_ave_reads_([0-9.]+)_([0-9.]+)$',name)
            if not match:raise ValueError('unexpected alternate frequency header')
            rows.append((name,records[name],float(match[2])))
        if not rows or sum(r[2] for r in rows)<=0:
            raise ValueError('invalid alternate frequencies')
        return rows
    return parse_frequency_fasta(path)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=Path('data/public_hcv_all'))
    parser.add_argument('--download',action='store_true')
    args=parser.parse_args()
    if args.download:fetch_all(args.data)
    prepare(args.data,parser=parse_all_source)
    path=args.data/'samples.json'
    manifest=json.loads(path.read_text())
    manifest.update({'source_doi':'10.5281/zenodo.3266795','license':'CC-BY-4.0',
                     'selection':'All 101 source specimen files and all sequence entries, no subsampling.',
                     'source_format_exceptions':{
                         '27GR':'One headerless sequence; whitespace removed, case normalized, frequency set to 1 within this single-record specimen.',
                         '34GR':'One headerless sequence; whitespace removed, case normalized, frequency set to 1 within this single-record specimen.',
                         '94GR':'Frequency percentages parsed from trailing values after _ave_reads_<count>_; normalized within specimen.'}})
    path.write_text(json.dumps(manifest,indent=2)+'\n')


if __name__=='__main__':main()
