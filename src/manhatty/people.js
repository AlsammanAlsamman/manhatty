/* manhatty people.js: who is using the site, and the notes / highlights they share (see manhatty/notes.py).
   Saving works on a page opened with a double-click (Chrome / Edge): the person allows the site folder once ("Enable saving"); the
   page then writes their own shared/notes/<user>.json/.js itself, one file per person, so nobody overwrites anyone. Under
   `manhatty serve` the server writes instead. Other browsers (Firefox, Safari) show the notes read-only.
   await People.init('../../', {chip: 'people'});   // path to the site root; element id for the user chip
   People.me, People.users, People.canWrite, People.loci(table) -> {notes: {locus: [..]}, hl: {locus: {color, user, time}}}
   await People.add({kind: 'note' | 'highlight' | 'delete', table, locus, gene, text, color, ref});  People.on(fn)  */
(function (root) {
  'use strict';
  const P = { root: '', users: [], me: null, canWrite: false, http: false, dir: null, fsa: false, byUser: {}, subs: [], ready: false };
  const esc = s => String(s == null ? '' : s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  const PAL = ['#2a78d6', '#d9690a', '#1baf7a', '#b04fb5', '#e34948', '#6250d6'];
  const css = `
  .pp-chip{display:inline-flex;align-items:center;gap:7px;padding:4px 10px 4px 4px;border:1px solid var(--line,#d5dae1);border-radius:20px;background:var(--card,#fff);
   color:var(--ink,#1c2430);font:600 13px system-ui,sans-serif;cursor:pointer}
  .pp-chip:hover{border-color:var(--known,#2a78d6)}.pp-chip .ro{font-weight:400;font-size:11px;color:var(--muted,#8a93a0)}
  .pp-av{display:inline-flex;align-items:center;justify-content:center;border-radius:50%;object-fit:cover;flex:none;color:#fff;font-weight:700;overflow:hidden;background:#8a93a0}
  .pp-ov{position:fixed;inset:0;background:rgba(10,14,20,.5);display:flex;align-items:center;justify-content:center;z-index:100}
  .pp-box{background:var(--card,#fff);color:var(--ink,#1c2430);border-radius:16px;padding:22px 24px;width:min(520px,92vw);box-shadow:0 12px 50px rgba(0,0,0,.3);font:14px system-ui,sans-serif}
  .pp-box h2{margin:0 0 4px;font-size:18px}.pp-box p{margin:0 0 16px;color:var(--ink2,#56606e);font-size:13px}
  .pp-list{display:grid;grid-template-columns:repeat(auto-fill,minmax(130px,1fr));gap:12px}
  .pp-u{display:flex;flex-direction:column;align-items:center;gap:8px;padding:14px 8px;border:1px solid var(--line,#d5dae1);border-radius:14px;cursor:pointer;background:none;
   color:inherit;font:600 14px system-ui,sans-serif}.pp-u:hover,.pp-u.on{border-color:var(--known,#2a78d6);box-shadow:0 0 0 3px rgba(42,120,214,.15)}
  .pp-skip{margin-top:14px;background:none;border:0;color:var(--muted,#8a93a0);cursor:pointer;font:12px system-ui,sans-serif;text-decoration:underline}`;
  function style() { if (document.getElementById('pp-css')) return; const s = document.createElement('style'); s.id = 'pp-css'; s.textContent = css; document.head.appendChild(s); }
  function script(src) {
    return new Promise(res => { const s = document.createElement('script'); s.src = src; s.onload = () => { s.remove(); res(true); }; s.onerror = () => { s.remove(); res(false); }; document.head.appendChild(s); });
  }
  P.user = id => P.users.find(u => u.id === id) || { id, name: id };
  P.avatar = (u, size) => {
    size = size || 28; u = typeof u === 'string' ? P.user(u) : u;
    if (u && u.image) return `<img class="pp-av" src="${esc(P.root + 'shared/users/' + u.image)}" alt="${esc(u.name)}" style="width:${size}px;height:${size}px">`;
    const n = String(u && u.name || '?'), c = PAL[[...n].reduce((a, ch) => a + ch.charCodeAt(0), 0) % PAL.length];
    return `<span class="pp-av" style="width:${size}px;height:${size}px;font-size:${Math.round(size * .42)}px;background:${c}">${esc(n.split(/\s+/).map(w => w[0]).join('').slice(0, 2).toUpperCase())}</span>`;
  };
  function chip() {
    const el = P.chipEl && document.getElementById(P.chipEl); if (!el || !P.users.length) return;
    el.innerHTML = `<button class="pp-chip" title="${P.canWrite ? 'Notes are saved; click to switch user' : 'Click to switch user'}">` +
      (P.me ? P.avatar(P.me, 26) + esc(P.user(P.me).name) : '<span class="pp-av" style="width:26px;height:26px">?</span>Who are you?') + '</button>' +
      (P.canWrite ? '' : P.fsa ? ' <button class="pp-chip pp-en" title="Allow this page to save notes in the site folder (asked once)">Enable saving</button>'
        : ' <span class="ro" title="This browser cannot save files from a page: use Chrome or Edge">read-only</span>');
    el.firstChild.onclick = () => ask(true);
    const en = el.querySelector('.pp-en'); if (en) en.onclick = () => P.enable().catch(e => alert(e.message));
  }
  function ask(force) {
    return new Promise(res => {
      if (!P.users.length) return res(null);
      const ov = document.createElement('div'); ov.className = 'pp-ov';
      ov.innerHTML = `<div class="pp-box"><h2>Who is opening?</h2><p>Your notes and highlights are saved under your name; everyone sees them.` +
        `${P.canWrite || P.fsa ? '' : ' (This browser can only show notes: use Chrome or Edge to add them.)'}</p>` +
        `<div class="pp-list">${P.users.map(u => `<button class="pp-u${u.id === P.me ? ' on' : ''}" data-u="${esc(u.id)}">${P.avatar(u, 72)}${esc(u.name)}</button>`).join('')}</div>` +
        `${force ? '' : '<button class="pp-skip">Just looking</button>'}</div>`;
      document.body.appendChild(ov);
      ov.onclick = e => {   // a user = sign in; "Just looking" = read only for this visit; a click outside closes the switcher
        const b = e.target.closest('.pp-u'), skip = e.target.closest('.pp-skip');
        if (b) { P.me = b.dataset.u; try { localStorage.setItem('mh-user', P.me); } catch (x) { } }
        else if (skip) { try { sessionStorage.setItem('mh-looking', '1'); } catch (x) { } }
        else if (!(e.target === ov && force)) return;
        ov.remove(); chip(); emit(); res(P.me);
      };
    });
  }
  async function readUser(id) {
    if (P.dir) {
      try { const f = await (await (await notesDir(false)).getFileHandle(id + '.json')).getFile(); P.byUser[id] = JSON.parse(await f.text() || '[]'); }
      catch (e) { P.byUser[id] = []; }
    } else if (P.http) {
      try { const r = await fetch(P.root + 'shared/notes/' + encodeURIComponent(id) + '.json?t=' + Date.now()); P.byUser[id] = r.ok ? await r.json() : []; } catch (e) { P.byUser[id] = []; }
    } else {
      if (root.manhatty) delete root.manhatty._s['notes:' + id];
      await script(P.root + 'shared/notes/' + encodeURIComponent(id) + '.js?t=' + Date.now()); P.byUser[id] = (root.manhatty && root.manhatty._s['notes:' + id]) || [];
    }
  }
  P.reload = async () => { await Promise.all(P.users.map(u => readUser(u.id))); emit(); };
  function emit() { P.subs.forEach(f => { try { f(); } catch (e) { console.error(e); } }); }
  P.on = f => P.subs.push(f);
  P.events = () => Object.values(P.byUser).flat().sort((a, b) => a.time < b.time ? -1 : a.time > b.time ? 1 : 0);
  /* folded state of one table: live notes per locus (oldest first) and the latest highlight per locus */
  P.loci = table => {
    const notes = {}, hl = {}, dead = new Set();
    const E = P.events().filter(e => !table || e.table === table);
    E.forEach(e => { if (e.kind === 'delete') dead.add(e.ref); });
    E.forEach(e => {
      if (e.kind === 'note' && !dead.has(e.id)) (notes[e.locus] = notes[e.locus] || []).push(e);
      else if (e.kind === 'highlight') hl[e.locus] = { color: e.color, user: e.user, time: e.time };
    });
    Object.keys(hl).forEach(k => { if (!hl[k].color) delete hl[k]; });
    return { notes, hl };
  };
  /* ---- saving from the page itself: the site folder's handle, kept in this browser (IndexedDB), permission asked once ---- */
  const siteKey = () => new URL(P.root || './', location.href).href;
  function idb(mode, fn) {
    return new Promise((res, rej) => {
      const o = indexedDB.open('manhatty', 1); o.onupgradeneeded = () => o.result.createObjectStore('dirs'); o.onerror = () => rej(o.error);
      o.onsuccess = () => { const t = o.result.transaction('dirs', mode), r = fn(t.objectStore('dirs')); t.oncomplete = () => res(r && r.result); t.onerror = () => rej(t.error); };
    });
  }
  async function notesDir(create) { return (await P.dir.getDirectoryHandle('shared', { create })).getDirectoryHandle('notes', { create }); }
  async function isSite(d) {   // the folder chosen must be this site: it holds shared/users/users.json with the same people
    try { const f = await (await (await (await d.getDirectoryHandle('shared')).getDirectoryHandle('users')).getFileHandle('users.json')).getFile();
      const u = JSON.parse(await f.text()); return u.map(x => x.id).sort().join() === P.users.map(x => x.id).sort().join(); } catch (e) { return false; }
  }
  P.enable = async () => {   // needs a click (browsers ask for folder access only after one)
    let d = P.dir0;
    if (d && (await d.requestPermission({ mode: 'readwrite' })) !== 'granted') d = null;
    if (!d) {
      alert('Choose the site folder (the one that holds index.html and the "shared" folder), then allow editing. This is asked once.');
      d = await root.showDirectoryPicker({ id: 'manhatty-site', mode: 'readwrite' });
      if (!(await isSite(d))) throw new Error('That folder is not this site: choose the folder that holds this site\'s index.html and "shared" folder.');
      await idb('readwrite', s => s.put(d, siteKey()));
    }
    P.dir0 = P.dir = d; P.canWrite = true; chip(); await P.reload(); return true;
  };
  async function writeOwn(ev) {   // the same checks and file format as manhatty/notes.py add_event
    const KINDS = ['note', 'highlight', 'delete'], COLORS = ['', 'yellow', 'green', 'red', 'blue', 'purple'], uid = P.me;
    if (!KINDS.includes(ev.kind)) throw new Error('unknown kind');
    const rnd = Array.from(crypto.getRandomValues(new Uint8Array(6)), b => b.toString(16).padStart(2, '0')).join('');
    const e = { id: rnd, user: uid, time: new Date().toISOString().replace(/\.\d+Z$/, '+00:00'), kind: ev.kind };
    ['table', 'locus', 'gene'].forEach(k => e[k] = String(ev[k] || '').slice(0, 200));
    if (!e.locus) throw new Error('event needs a locus');
    if (ev.kind === 'note') { e.text = String(ev.text || '').trim().slice(0, 5000); if (!e.text) throw new Error('a note needs text'); }
    else if (ev.kind === 'highlight') { e.color = String(ev.color || ''); if (!COLORS.includes(e.color)) throw new Error('unknown colour'); }
    else e.ref = String(ev.ref || '');
    const go = async () => {
      const nd = await notesDir(true); let events = [];
      try { events = JSON.parse(await (await (await nd.getFileHandle(uid + '.json')).getFile()).text() || '[]'); } catch (x) { events = []; }
      if (e.kind === 'delete' && !events.some(x => x.id === e.ref && x.kind === 'note')) throw new Error('only your own notes can be deleted');
      events.push(e);
      const put = async (name, text) => { const w = await (await nd.getFileHandle(name, { create: true })).createWritable(); await w.write(text); await w.close(); };
      await put(uid + '.json', JSON.stringify(events));   // each write lands whole: the browser writes a copy and swaps it in on close
      await put(uid + '.js', `manhatty.put(${JSON.stringify('notes:' + uid)},${JSON.stringify(events)});\n`);
      return events;
    };
    return navigator.locks ? navigator.locks.request('manhatty-notes-' + uid, go) : go();   // two tabs of one person: one at a time
  }
  P.add = async ev => {
    if (!P.canWrite && P.fsa) await P.enable();
    if (!P.canWrite) throw new Error('This browser can only show notes: open the page in Chrome or Edge to add notes.');
    if (!P.me) { await ask(true); if (!P.me) throw new Error('choose who you are first'); }
    if (P.dir) { P.byUser[P.me] = await writeOwn(ev); emit(); return { events: P.byUser[P.me] }; }
    const r = await fetch(P.root + 'api/notes', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ user: P.me, event: ev }) });
    const j = await r.json(); if (!r.ok) throw new Error(j.error || r.statusText);
    P.byUser[P.me] = j.events; emit(); return j;
  };
  P.when = t => { const d = new Date(t); return isNaN(d) ? '' : d.toLocaleString(undefined, { year: 'numeric', month: 'short', day: 'numeric', hour: '2-digit', minute: '2-digit' }); };
  P.init = async (siteRoot, opt) => {
    opt = opt || {}; P.root = siteRoot || ''; P.chipEl = opt.chip; P.http = /^https?:$/.test(location.protocol); style();
    root.manhatty = root.manhatty || { _s: {}, put(k, v) { this._s[k] = v; } };
    if (P.http) { try { const r = await fetch(P.root + 'api/ping'); P.canWrite = r.ok && (await r.json()).write === true; } catch (e) { P.canWrite = false; } }
    if (P.http) { try { const r = await fetch(P.root + 'shared/users/users.json?t=' + Date.now()); P.users = r.ok ? await r.json() : []; } catch (e) { P.users = []; } }
    if (!P.users.length) { await script(P.root + 'shared/users/users.js'); P.users = (root.manhatty._s.users) || []; }
    if (!P.canWrite && typeof root.showDirectoryPicker === 'function' && P.users.length) {
      P.fsa = true;
      try { const d = await idb('readonly', s => s.get(siteKey())); if (d) { P.dir0 = d; if ((await d.queryPermission({ mode: 'readwrite' })) === 'granted') { P.dir = d; P.canWrite = true; } } } catch (e) { }
    }
    try { const m = localStorage.getItem('mh-user'); if (P.users.some(u => u.id === m)) P.me = m; } catch (e) { }
    chip();
    let looking = false; try { looking = sessionStorage.getItem('mh-looking') === '1'; } catch (e) { }
    if (!P.me && P.users.length && !looking && opt.ask !== false) await ask(false);
    await P.reload(); P.ready = true;
    setInterval(P.reload, 20000);   // notes others add (synced into this folder by Dropbox) show up within 20 s
    return P;
  };
  root.People = P;
})(typeof window !== 'undefined' ? window : globalThis);
