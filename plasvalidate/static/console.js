/* PlasValidate operator console — live status without wiping the batch controls.
   The run sections are server-rendered (checkboxes + inputs are real form state);
   polling only rewrites each row's status + deliverables cells by id. */

function pill(r) {
  if (r.status === 'pending') return '<span class="pl pend">Pending</span>';
  if (r.status === 'queued')  return '<span class="pl pend">Queued</span>';
  if (r.status === 'running') return '<span class="pl run"><span class="sp-ring"></span>' + (r.stage || 'Running') + '</span>';
  if (r.status === 'error')   return '<span class="pl fail">Error</span>';
  var v = r.verdict || 'Done';
  var c = v === 'PASS' ? 'pass' : (v === 'WARN' ? 'warn' : (v === 'FAIL' ? 'fail' : 'pend'));
  return '<span class="pl ' + c + '">' + v + '</span>';
}

function delivCell(r) {
  if (!r.viewable) return '<span class="bc">—</span>';
  var h = '<span class="dl"><a href="/samples/' + r.sample_id + '/report" target="_blank">Report</a>';
  if (r.status === 'done') {
    h += '<a href="/samples/' + r.sample_id + '/download/fasta">FASTA</a>';
    h += '<a href="/samples/' + r.sample_id + '/download/gbk">GBK</a>';
  }
  return h + '</span>';
}

function fmtDur(s) {
  if (s == null) return '—';
  s = Math.round(s);
  if (s >= 3600) return Math.floor(s / 3600) + 'h ' + Math.floor((s % 3600) / 60) + 'm';
  var m = Math.floor(s / 60), sec = s % 60;
  return m ? (m + 'm ' + sec + 's') : (sec + 's');
}

function sizeCell(r) {
  return r.length ? (r.length.toLocaleString() + ' bp') : '—';
}

function timeCell(r) {
  if (r.status === 'done') return fmtDur(r.elapsed);
  if (r.status === 'running') {
    var t = fmtDur(r.elapsed);
    if (r.eta != null) t += ' <span class="eta">· ~' + fmtDur(r.eta) + ' left</span>';
    return t;
  }
  return '—';
}

function applyRows(rows) {
  rows.forEach(function (r) {
    var s = document.getElementById('status-' + r.sample_id);
    if (s) s.innerHTML = pill(r);
    var d = document.getElementById('deliv-' + r.sample_id);
    if (d) d.innerHTML = delivCell(r);
    var sz = document.getElementById('size-' + r.sample_id);
    if (sz) sz.textContent = sizeCell(r);
    var tm = document.getElementById('time-' + r.sample_id);
    if (tm) tm.innerHTML = timeCell(r);
  });
}

function applySummary(s) {
  var el = document.getElementById('sum');
  if (el && s) {
    var html = '<b>' + s.total + '</b> sample(s) · <span class="run">' + s.running +
      ' running</span> (' + s.pipeline_workers + ' workers) · ' + s.pending +
      ' pending · ' + s.done + ' done';
    if (s.eta != null && s.eta > 0) html += ' · <b>~' + fmtDur(s.eta) + '</b> remaining';
    el.innerHTML = html;
  }
}

function poll() {
  fetch('/api/jobs', { cache: 'no-store' })
    .then(function (r) { return r.json(); })
    .then(function (d) { applyRows(d.rows || []); applySummary(d.summary); setTimeout(poll, 1500); })
    .catch(function () { setTimeout(poll, 2500); });
}

// select-all + selected-count, scoped to each run's form.
function selCount(form) {
  if (!form) return;
  var n = form.querySelectorAll('.rowcb:checked').length;
  var c = form.querySelector('.selcount');
  if (c) c.textContent = n ? (n + ' selected') : 'Select all';
}

document.addEventListener('change', function (e) {
  if (e.target.classList.contains('selall')) {
    var form = e.target.closest('form');
    form.querySelectorAll('.rowcb').forEach(function (cb) { cb.checked = e.target.checked; });
    selCount(form);
  } else if (e.target.classList.contains('rowcb')) {
    selCount(e.target.closest('form'));
  }
});

poll();
