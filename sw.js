// Setzt die Kopfzeilen für "cross-origin isolation". Nur damit erlaubt der Browser geteilten Speicher und so
// mehrere Rechen-Threads; GitHub Pages kann diese Kopfzeilen nicht selbst senden. Es wird nichts zwischengespeichert.
self.addEventListener('install', () => self.skipWaiting());
self.addEventListener('activate', e => e.waitUntil(self.clients.claim()));
self.addEventListener('fetch', e => {
  const q = e.request;
  if (new URL(q.url).origin !== location.origin || (q.cache === 'only-if-cached' && q.mode !== 'same-origin')) return;
  e.respondWith(fetch(q).then(r => {
    if (r.status === 0 || r.type === 'opaqueredirect') return r;
    const h = new Headers(r.headers);
    h.set('Cross-Origin-Opener-Policy', 'same-origin'); h.set('Cross-Origin-Embedder-Policy', 'require-corp');
    return new Response([101, 204, 205, 304].includes(r.status) ? null : r.body, { status: r.status, statusText: r.statusText, headers: h });
  }));
});
