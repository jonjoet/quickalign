/** Range-capable static server for render_bundle.mjs: JBrowse Web at /, the bundle at /bundle/, configs from memory. */
import { createReadStream, existsSync, statSync } from 'node:fs';
import { createServer } from 'node:http';
import { extname, resolve, sep } from 'node:path';

const WEB_ROOT = '/opt/jbrowse';
const MIME = {
  '.html': 'text/html', '.js': 'text/javascript', '.json': 'application/json', '.css': 'text/css',
  '.wasm': 'application/wasm', '.svg': 'image/svg+xml', '.png': 'image/png',
};

export async function serve(bundle, configs) {
  const roots = [['/bundle/', resolve(bundle)], ['/', WEB_ROOT]];
  const server = createServer((req, res) => {
    try {
      const pathname = decodeURIComponent(new URL(req.url, 'http://localhost').pathname);
      if (configs.has(pathname)) {
        res.setHeader('Content-Type', 'application/json');
        res.end(JSON.stringify(configs.get(pathname)));
        return;
      }
      const [prefix, root] = roots.find(([p]) => pathname.startsWith(p));
      const path = resolve(root, pathname.slice(prefix.length) || 'index.html');
      if (!(path === root || path.startsWith(root + sep)) || !existsSync(path) || !statSync(path).isFile()) {
        res.writeHead(404);
        res.end();
        return;
      }
      const { size } = statSync(path);
      res.setHeader('Content-Type', MIME[extname(path)] || 'application/octet-stream');
      res.setHeader('Accept-Ranges', 'bytes');
      const range = /^bytes=(\d+)-(\d*)$/.exec(req.headers.range || '');
      if (range && size) {
        const start = Number(range[1]);
        const end = range[2] ? Math.min(Number(range[2]), size - 1) : size - 1;
        if (start > end) { res.writeHead(416); res.end(); return; }
        res.writeHead(206, { 'Content-Range': `bytes ${start}-${end}/${size}`, 'Content-Length': end - start + 1 });
        createReadStream(path, { start, end }).pipe(res);
      } else {
        res.writeHead(200, { 'Content-Length': size });
        createReadStream(path).pipe(res);
      }
    } catch (error) {
      res.writeHead(500);
      res.end(String(error));
    }
  });
  await new Promise(done => server.listen(0, '127.0.0.1', done));
  return { url: `http://127.0.0.1:${server.address().port}`, close: () => new Promise(done => server.close(done)) };
}
