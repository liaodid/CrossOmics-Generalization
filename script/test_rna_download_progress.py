"""Exercise byte accounting and actual HTTP downloads without large remote files."""
from pathlib import Path
import sys, unittest, tempfile, io, gzip, contextlib, threading
from http.server import ThreadingHTTPServer, BaseHTTPRequestHandler
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'tmp/rna24_deps'),str(ROOT/'tmp/rna_expansion_deps'),str(ROOT/'script')]
import rna_expansion_common as common

PAYLOAD=b'protein-rna-progress\n'*1000
class Handler(BaseHTTPRequestHandler):
    def do_GET(self):
        if self.path=='/range':
            first,last=map(int,self.headers['Range'].removeprefix('bytes=').split('-'))
            self.send_response(206);self.send_header('Content-Range',f'bytes {first}-{last}/{len(PAYLOAD)}')
            self.send_header('Content-Length',str(last-first+1));self.end_headers()
            self.wfile.write(PAYLOAD[first:last+1]);return
        self.send_response(200)
        if self.path!='/unknown':self.send_header('Content-Length',str(len(PAYLOAD)+(5 if self.path=='/truncated' else 0)))
        self.end_headers();self.wfile.write(PAYLOAD)
    def log_message(self,*args):pass

class ProgressTests(unittest.TestCase):
    def test_sciplex_urls_exist_in_official_file_inventory(self):
        import rna_expand_sciplex as sci
        import re
        inventory=(ROOT/'tmp/rna_expansion/sciplex_listing.html').read_text(encoding='utf8')
        published=set(re.findall(r'href="([^"]+)"',inventory))
        self.assertEqual(set(sci.FILES.values())-published,set(),'Configured sci-Plex filenames absent from official GEO listing')
    def test_tahoe_counts_network_bytes_but_not_cache_hits(self):
        import rna_expand_tahoe as tahoe
        self.assertTrue(hasattr(tahoe,'network_progress'),'Need Tahoe range traffic display')
        server=ThreadingHTTPServer(('127.0.0.1',0),Handler)
        thread=threading.Thread(target=server.serve_forever,daemon=True);thread.start()
        try:
            with tahoe.network_progress('fixture') as bar:
                with tahoe.HTTPRange(f'http://127.0.0.1:{server.server_port}/range',len(PAYLOAD)) as stream:
                    self.assertEqual(stream.read(100),PAYLOAD[:100])
                    count=bar.n;self.assertEqual(count,len(PAYLOAD))
                    stream.seek(0);self.assertEqual(stream.read(100),PAYLOAD[:100]);self.assertEqual(bar.n,count)
                self.assertIsNone(bar.total)
            self.assertIsNone(tahoe._network_bar)
        finally:server.shutdown();server.server_close();thread.join()
    def test_compressed_progress_counts_wire_bytes_and_preserves_payload(self):
        self.assertTrue(hasattr(common,'ProgressReader'),'Need compressed-byte reader for gzip downloads')
        packed=gzip.compress(PAYLOAD)
        with common.byte_progress(len(packed),'fixture') as bar:
            with gzip.GzipFile(fileobj=common.ProgressReader(io.BytesIO(packed),bar)) as f:
                self.assertEqual(f.read(),PAYLOAD)
            self.assertEqual(bar.n,len(packed))
    def test_unknown_size_does_not_invent_a_total(self):
        self.assertTrue(hasattr(common,'byte_progress'),'Need unknown-size progress support')
        with common.byte_progress(None,'fixture') as bar:
            self.assertIsNone(bar.total)
            self.assertIsNotNone(bar.bar_format,'Unknown-byte total needs explicit format without ETA')
            self.assertNotIn('{remaining}',bar.bar_format)
            self.assertNotIn('{percentage',bar.bar_format)
            self.assertEqual(common.ProgressReader(io.BytesIO(b'abc'),bar).read(),b'abc')
            self.assertEqual(bar.n,3)
    def test_download_visible_and_failed_download_not_published(self):
        server=ThreadingHTTPServer(('127.0.0.1',0),Handler)
        thread=threading.Thread(target=server.serve_forever,daemon=True);thread.start()
        try:
            with tempfile.TemporaryDirectory() as td:
                for endpoint in ['/known','/unknown']:
                    dest=Path(td)/endpoint[1:];logs=io.StringIO()
                    with contextlib.redirect_stderr(logs):common.download(f'http://127.0.0.1:{server.server_port}{endpoint}',dest)
                    self.assertEqual(dest.read_bytes(),PAYLOAD)
                    self.assertIn('下载',logs.getvalue())
                dest=Path(td)/'truncated'
                with self.assertRaises(Exception):common.download(f'http://127.0.0.1:{server.server_port}/truncated',dest)
                self.assertFalse(dest.exists())
                self.assertFalse(dest.with_suffix('.receipt.json').exists())
        finally:server.shutdown();server.server_close();thread.join()

if __name__=='__main__':unittest.main(verbosity=2)
