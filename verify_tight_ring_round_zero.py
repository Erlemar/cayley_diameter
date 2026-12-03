"""Recompute the conservative round-zero seam domain from Claude's archived raw inputs."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
import lzma
import mmap
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
FILES=(
    ('red_blk63','2f279bd6cd363841b1c43b8a73ff94c798451efc290cfdd7fdebc16178f5fa4b',
     'e2e1e7ccf16887153dbd8315606d7c8a0ff4d4ba56b02da76ed19a64b02930f4'),
    ('seam_blk63_r0','a16900924f9f5256ecd4237416ffff13105f22ffeae13115f58eef69b01d5e39',
     '8a5c534636903bada9706f8a1361da0cc1804e1d327a651cc5722a7063daa102'),
    ('alive_blk63','3ea9198b9301cd37ae2588586b632d1b6e9ba4967033150ba8e59f4efacef426',
     '9bd2971b18505bc41a82fe3a53b1ae751759ee733e66bbcc76e09c7f92e8eb37'),
)
OUTPUT='8b2beff5d1ea7603b16ec1107d3b03ded1669022615df5eb10230efbf93ad117'


def small_cycles(original,conservative):
    def has(buf,word):
        left,right=0,len(buf)//11
        while left<right:
            mid=(left+right)//2
            if buf[11*mid:11*mid+10]<word:left=mid+1
            else:right=mid
        return buf[11*left:11*left+10]==word
    with original.open('rb') as old,conservative.open('rb') as new:
        with mmap.mmap(old.fileno(),0,access=mmap.ACCESS_READ) as a,mmap.mmap(new.fileno(),0,access=mmap.ACCESS_READ) as b:
            for n,wanted in ((3,['023','233']),(4,['0024','2334','3345','3355'])):
                found=[]
                for w in map(bytes,product(b'012345',repeat=n)):
                    if any(w[j:]+w[:j]<=w for j in range(1,n)):continue
                    repeated=w*5
                    windows=[repeated[i:i+10] for i in range(n)]
                    if all(has(b,k) for k in windows) and not all(has(a,k) for k in windows):found.append(w.decode())
                assert found==wanted
                print('New primitive cycles of period',n,found)


def run(kernel,inputs,export):
    with TemporaryDirectory() as tmp:
        root=Path(tmp)
        paths=[]
        for name,compressed_hash,raw_hash in FILES:
            base='CLAUDE_'+name+'.txt.xz'
            parts=[inputs/base] if (inputs/base).is_file() else [inputs/(base+'.parta'),inputs/(base+'.partb')]
            compressed=b''.join(p.read_bytes() for p in parts)
            assert sha256(compressed).hexdigest()==compressed_hash
            dest=root/(name+'.txt')
            raw=lzma.decompress(compressed)
            assert sha256(raw).hexdigest()==raw_hash
            dest.write_bytes(raw)
            del raw
            paths.append(dest)
        output=export or root/'conservative.txt'
        subprocess.run([kernel,*paths,output],check=True)
        assert sha256(output.read_bytes()).hexdigest()==OUTPUT
        small_cycles(paths[-1],output)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    p=ArgumentParser(description=__doc__)
    p.add_argument('--kernel',type=Path,required=True)
    p.add_argument('--inputs',type=Path,default=HERE)
    p.add_argument('--export',type=Path,help='Retain the conservative suffix-sensitive text file.')
    args=p.parse_args()
    run(args.kernel.resolve(),args.inputs,args.export)
