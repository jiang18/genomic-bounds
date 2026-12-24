"""Optional refresh from GCTB. Python 3.10+, curl. Only leading compressed ranges are requested."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import csv,hashlib,io,re,struct,subprocess,zipfile,zlib

URL='https://gctbhub.cloud.edu.au/data/SBayesRC/resources/v2.0/LD/Imputed/ukbEUR_Imputed.zip'
SIZE=57939878464  # April 2023 release, bytes
def read_range(start,length):
    raw=subprocess.check_output(['curl','-fsS','--max-time','60','--max-filesize',str(length),
        '--retry','4','-r',f'{start}-{start+length-1}',URL])
    assert len(raw)==length
    return raw

class Tail(io.BytesIO):
    """Expose the last portion of a remote archive at its original offsets to zipfile."""
    def __init__(self,data):
        super().__init__(data)
        self.shift=SIZE-len(data)
    def seek(self,pos,whence=0):
        return super().seek(pos if whence else pos-self.shift,whence)+self.shift
    def tell(self):
        return super().tell()+self.shift

def fetch(item):
    block=int(re.search(r'block(\d+)',item.filename)[1]) if item.filename.endswith('.bin') else 0
    raw=read_range(item.header_offset,32768 if block else item.compress_size+256)
    assert item.compress_type==8 and raw[:4]==b'PK\x03\x04'
    fn,ext=struct.unpack_from('<HH',raw,26)
    assert raw[30:30+fn].decode()==item.filename
    start=30+fn+ext
    data=zlib.decompressobj(-15).decompress(raw[start:start+item.compress_size])
    if block:
        m,q,t,p=struct.unpack_from('<iiff',data)
        assert (m+1)*q*4+16==item.file_size and len(data)>=16+4*q
        data=data[:16+4*q]
        assert hashlib.sha256(data).hexdigest()==checks[block]
    else:
        assert zlib.crc32(data)==item.CRC
    Path('parts',str(block)).write_bytes(data)

if __name__=='__main__':
    checks={int(x['block']):x['prefix_sha256'] for x in csv.DictReader(open('checksums.csv'))}
    Path('parts').mkdir(exist_ok=True)
    with zipfile.ZipFile(Tail(read_range(SIZE-524288,524288))) as archive:
        items=[item for item in archive.filelist if item.filename.endswith(('.eigen.bin','ldm.info'))]
        assert len(items)==592
        with ThreadPoolExecutor(max_workers=6) as pool:
            for n,_ in enumerate(pool.map(fetch,items),1):
                if n%50==0 or n==592:print(n,'of',len(items),flush=True)
