/* Workers & queue log page - polls /api/logs (RQ introspection). */

function esc(s) {
  return (s == null ? '' : String(s)).replace(/[&<>"]/g, function (m) {
    return { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[m];
  });
}

function sampleLabel(x) {
  if (!x) return '<span class="bc">-</span>';
  if (x.alias) return esc(x.alias) + ' <span class="bc">(' + esc(x.barcode) + ', run #' + x.run_id + ')</span>';
  return '<span class="bc">sample ' + (x.sample_id != null ? x.sample_id : '?') + '</span>';
}

function stat(n, label) {
  return '<span class="stat"><b>' + n + '</b>' + label + '</span>';
}

function fmtBytes(b) {
  if (b == null) return '-';
  var u = ['B', 'KB', 'MB', 'GB', 'TB'], i = 0;
  while (b >= 1024 && i < u.length - 1) { b /= 1024; i++; }
  return (b < 10 && i > 0 ? b.toFixed(1) : Math.round(b)) + ' ' + u[i];
}

function gauge(key, val, sub, pct) {
  var v = document.getElementById('u-' + key + '-v');
  var b = document.getElementById('u-' + key + '-b');
  var s = document.getElementById('u-' + key + '-s');
  if (v) v.textContent = val;
  if (s) s.textContent = sub || '';
  if (b) {
    var p = pct == null ? 0 : Math.max(0, Math.min(100, pct));
    b.style.width = p + '%';
    b.className = p >= 90 ? 'hot' : (p >= 75 ? 'warm' : '');
  }
}

function renderUsage(u) {
  u = u || {};
  var cpu = u.cpu, ram = u.ram, sto = u.storage;
  gauge('cpu', cpu ? cpu.pct + '%' : '-',
    cpu ? ('load ' + cpu.load1 + ' / ' + cpu.cores + ' cores') : 'unavailable', cpu && cpu.pct);
  gauge('ram', ram ? ram.pct + '%' : '-',
    ram ? (fmtBytes(ram.used) + ' / ' + fmtBytes(ram.total)) : 'unavailable', ram && ram.pct);
  gauge('sto', sto ? sto.pct + '%' : '-',
    sto ? (fmtBytes(sto.used) + ' / ' + fmtBytes(sto.total) + ' · ' + fmtBytes(sto.free) + ' free') : 'unavailable',
    sto && sto.pct);
}

function render(d) {
  renderUsage(d.usage);                 // host stats are independent of the RQ queue state
  var err = document.getElementById('err');
  if (!d.ok) {
    err.style.display = 'block';
    err.textContent = d.error || 'Queue unavailable.';
    return;
  }
  err.style.display = 'none';
  var c = d.counts;
  document.getElementById('counts').innerHTML =
    stat(c.workers, 'workers') + stat(c.running, 'running') + stat(c.queued, 'queued') +
    stat(c.finished, 'finished') + stat(c.failed, 'failed');

  document.getElementById('workers').innerHTML = d.workers.length ? d.workers.map(function (w) {
    var busy = w.state === 'busy';
    return '<tr><td class="mono">' + esc(w.name) + '</td>' +
      '<td><span class="pl ' + (busy ? 'run' : 'pend') + '">' + (busy ? '<span class="sp-ring"></span>Busy' : 'Idle') + '</span></td>' +
      '<td>' + (w.current ? sampleLabel(w.current) : '<span class="bc">-</span>') + '</td>' +
      '<td class="ln">' + w.successful + '</td><td class="ln">' + w.failed + '</td></tr>';
  }).join('') : '<tr><td colspan="5" class="hint">No workers connected. Start them with <code>plasvalidate serve</code> or <code>plasvalidate worker</code>.</td></tr>';

  document.getElementById('qc').textContent = c.queued;
  document.getElementById('queued').innerHTML = d.queued.length
    ? d.queued.map(function (x) { return '<tr><td><span class="bc">#' + (x.pos || '?') + '</span> ' + sampleLabel(x) + '</td></tr>'; }).join('')
    : '<tr><td class="hint">Queue empty.</td></tr>';

  document.getElementById('fc').textContent = c.failed;
  document.getElementById('failed').innerHTML = d.failed.length
    ? d.failed.map(function (x) { return '<tr><td>' + sampleLabel(x) + '</td><td class="bc">' + esc(x.error || '') + '</td></tr>'; }).join('')
    : '<tr><td class="hint">None.</td></tr>';
}

function poll() {
  fetch('/api/logs', { cache: 'no-store' })
    .then(function (r) { return r.json(); })
    .then(function (d) { render(d); setTimeout(poll, 2000); })
    .catch(function () { setTimeout(poll, 3000); });
}
poll();

// Deploy card: while a redeploy is asked for or running, reload when its state changes (the
// service restarts part-way, so a failed fetch just tries again).
(function watchDeploy() {
  var card = document.getElementById('deploy-card');
  if (!card) return;
  var start = card.getAttribute('data-state');
  if (start !== 'requested' && start !== 'running') return;
  function check() {
    fetch('/api/redeploy', { cache: 'no-store' })
      .then(function (r) { if (!r.ok) throw new Error(r.status); return r.json(); })
      .then(function (d) {
        if (d.state !== start) location.reload();
        else setTimeout(check, 5000);
      })
      .catch(function () { setTimeout(check, 5000); });
  }
  setTimeout(check, 5000);
})();
