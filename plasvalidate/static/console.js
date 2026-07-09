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
    h += '<a href="/samples/' + r.sample_id + '/reference-validation">Validate</a>';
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
    if (r.eta != null) t += '<div class="eta">~' + fmtDur(r.eta) + ' left</div>';
    return t;
  }
  return '—';
}

function applyRows(rows) {
  var runTotal = {};
  rows.forEach(function (r) {
    var s = document.getElementById('status-' + r.sample_id);
    if (s) s.innerHTML = pill(r);
    var d = document.getElementById('deliv-' + r.sample_id);
    if (d) d.innerHTML = delivCell(r);
    var sz = document.getElementById('size-' + r.sample_id);
    if (sz) sz.textContent = sizeCell(r);
    var tm = document.getElementById('time-' + r.sample_id);
    if (tm) tm.innerHTML = timeCell(r);
    if (r.elapsed) runTotal[r.run_id] = (runTotal[r.run_id] || 0) + r.elapsed;
  });
  // per-run total processing time (sum of sample durations)
  Object.keys(runTotal).forEach(function (rid) {
    var el = document.getElementById('runtime-' + rid);
    if (el) el.textContent = fmtDur(runTotal[rid]);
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
  } else if (e.target.classList.contains('rowcfg')) {
    // Inline per-sample configuration. If the sample has already STARTED a report
    // (running or done), changing config prompts a rerun; declining reverts to the
    // config it ran on. A queued/pending sample just picks up the new config on its
    // own (the worker reads config at job start), so it saves silently.
    var sel = e.target, id = sel.getAttribute('data-sample');
    var prev = sel.getAttribute('data-prev') || '';
    var cell = document.getElementById('status-' + id);
    var t = cell ? cell.textContent.trim().toLowerCase() : '';
    var started = t && t !== 'pending' && t !== 'queued' && t !== 'error';
    function revert() { sel.value = prev; sel.classList.toggle('assigned', prev !== ''); }

    var rerun = false;
    if (started) {
      if (confirm('This sample has already been run. Rerun it with the new configuration?')) {
        rerun = true;
      } else { revert(); return; }
    }

    var body = new URLSearchParams();
    body.set('configuration_id', sel.value);
    if (rerun) body.set('rerun', '1');
    sel.classList.toggle('assigned', sel.value !== '');
    sel.classList.remove('err', 'saved');
    sel.classList.add('saving');
    fetch('/samples/' + id + '/set-config', { method: 'POST', body: body })
      .then(function (r) {
        sel.classList.remove('saving');
        if (!r.ok) { sel.classList.add('err'); revert(); return; }
        sel.setAttribute('data-prev', sel.value);   // new baseline
        sel.classList.add('saved');
        setTimeout(function () { sel.classList.remove('saved'); }, 900);
      })
      .catch(function () { sel.classList.remove('saving'); sel.classList.add('err'); revert(); });
  }
});

// "Run selected": if some picked samples are already run/queued (a plain run would
// silently skip them), ask whether to requeue them. OK → requeue the whole selection;
// Cancel → run only the not-yet-run ones (submit to the plain run route).
document.addEventListener('click', function (e) {
  var btn = e.target.closest('button');
  if (!btn) return;
  var action = btn.getAttribute('formaction') || '';
  if (!/\/run$/.test(action) || btn.name === 'run_all') return;   // only "Run selected"
  var form = btn.closest('form');
  var checked = form.querySelectorAll('.rowcb:checked');
  if (!checked.length) return;
  var already = 0;
  checked.forEach(function (cb) {
    var cell = document.getElementById('status-' + cb.value);
    var t = cell ? cell.textContent.trim().toLowerCase() : '';
    if (t && t !== 'pending' && t !== 'error') already++;   // done / queued / running
  });
  if (already > 0) {
    e.preventDefault();
    var requeue = confirm(already + ' selected sample(s) have already been run or are queued. '
      + 'Do you want to requeue these samples?');
    form.setAttribute('action', requeue ? action.replace(/\/run$/, '/requeue') : action);
    form.submit();
  }
});

poll();
