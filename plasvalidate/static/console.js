/* PlasValidate operator console - live status without wiping the batch controls.
   The run sections are server-rendered (checkboxes + inputs are real form state);
   polling only rewrites each row's status + deliverables cells by id. */

function escAttr(s) {
  return String(s == null ? '' : s).replace(/&/g, '&amp;').replace(/"/g, '&quot;')
    .replace(/</g, '&lt;').replace(/>/g, '&gt;');
}

function killBtn(id, name) {
  return ' <button type="button" class="killbtn" data-sample="' + id + '" title="Force-kill this pipeline run" aria-label="Force-kill ' +
    escAttr(name || 'this sample') + '">✕</button>';
}

function pill(r) {
  if (r.status === 'pending') return '<span class="pl pend">Pending</span>';
  if (r.status === 'queued')  return '<span class="pl pend">Queued' + (r.queue_pos ? ' · #' + r.queue_pos : '') + '</span>' + killBtn(r.sample_id, r.alias || r.barcode);
  if (r.status === 'running') return '<span class="pl run"><span class="sp-ring"></span>' + (r.stage || 'Running') + '</span>' + killBtn(r.sample_id, r.alias || r.barcode);
  if (r.status === 'error') {
    // the error in plain words, with the raw text after it (jobs.explain_error)
    var h = r.error_help, txt = h ? h.headline + '.\n' + h.advice + '\n\nDetails:\n' + (r.error || '') : r.error;
    return '<button type="button" class="pl fail err-pill" aria-haspopup="dialog" title="' + escAttr(h ? h.headline : 'click for the error') +
      '" data-err="' + escAttr(txt) + '">Error ⓘ</button>';
  }
  var v = r.verdict || 'Done';
  var c = v === 'PASS' ? 'pass' : (v === 'WARN' ? 'warn' : (v === 'FAIL' ? 'fail' : 'pend'));
  // Explain a WARN/FAIL at a glance: hover the pill for the reason (e.g. un-polished draft).
  // MIX: the sample's reads include another sample's plasmid from this run (the cross-check)
  var xc = r.second_plasmid ? '<span class="mixflag" title="' + escAttr(r.mix_tip || r.second_plasmid) + '">MIX</span>' : '';
  // FAST: made with the Fast preset; the tip names the checks it did not run
  if (r.preset_note) xc += '<span class="fastflag" title="' + escAttr(r.preset_note) + '">' + escAttr((r.preset || '').toUpperCase()) + '</span>';
  // SAME: another sample of the run delivered the same plasmid
  // (a link to their comparison, #38)
  if (r.same_as) {
    var st = escAttr(r.same_as.charAt(0).toUpperCase() + r.same_as.slice(1));
    xc += r.same_link ? '<a href="' + escAttr(r.same_link) + '" class="sameflag" title="' + st + '. Click to compare them.">SAME</a>'
                      : '<span class="sameflag" title="' + st + '">SAME</span>';
  }
  // the clone to pick for its design (#34), opening every clone of it side by side
  if (r.best) xc += '<a class="bestflag" href="' + escAttr(r.best.url) + '" title="' + escAttr(r.best.tip) +
    '" aria-label="Best clone of ' + escAttr(r.best.design) + '">★</a>';
  if ((v === 'WARN' || v === 'FAIL') && r.reason)
    return '<span class="pl ' + c + '" title="' + escAttr(r.reason) + '">' + v + ' ⓘ<span class="vh">: ' + escAttr(r.reason) + '</span></span>' + xc;
  return '<span class="pl ' + c + '">' + v + '</span>' + xc;
}

function delivCell(r) {
  var more = '<a href="/samples/' + r.sample_id + '/add-reads" title="Add reads to this sample and run it again">Add reads</a>';
  if (!r.viewable) return r.status === 'error' ? '<span class="dl">' + more + '</span>' : '<span class="bc">-</span>';
  // The report opens at its own public hash link (the same link you'd share). Fall back to the
  // owner route only if a public_id somehow isn't present, so we never emit a broken /r/ link.
  var reportHref = r.public_id ? '/r/' + escAttr(r.public_id) : '/samples/' + r.sample_id + '/report';
  var h = '<span class="dl"><a href="' + reportHref + '" target="_blank">Report</a>';
  if (r.status === 'done') {
    // a blank well has no sequence: nothing to download as one, or to validate
    if (!r.control) h += '<a href="/samples/' + r.sample_id + '/download/fasta">FASTA</a>';
    // GBK, Export, Validate and Copy link under "⋯" (as the server-rendered deliv_cell), so
    // the column stays narrow. The Copy link is the report's public hash link, the same URL
    // the Report link opens, so you can grab it without opening.
    h += '<details class="dlmore"><summary title="GenBank, export, validate, copy link" aria-label="More for ' + escAttr(r.alias || r.barcode) + '">⋯</summary><span class="dlmenu">';
    if (!r.control) h += '<a href="/samples/' + r.sample_id + '/download/gbk" title="The annotated plasmid as GenBank">GenBank (GBK)</a>';
    // a sample holding two versions of its plasmid: the other one, built from its reads
    if (r.second_version_url) h += '<a href="' + escAttr(r.second_version_url) + '" title="The other version of the plasmid in this sample, built from the reads that carry it">Second version (FASTA)</a>';
    h += '<a href="/samples/' + r.sample_id + '/export" title="The report and every deliverable as one zip">Export (zip)</a>';
    if (!r.control) h += '<a href="/samples/' + r.sample_id + '/reference-validation">Validate against a design</a>';
    h += '<a href="/samples/' + r.sample_id + '/add-reads" title="Reads from another flow cell, or a top-up run: added to this sample, which runs again on all of them">Add reads</a>';
    if (r.public_id)
      h += '<a href="#" class="sharebtn" data-share="/r/' + escAttr(r.public_id) +
           '" title="Copy this report\'s public link - anyone with it can view this one report">Copy link</a>';
    h += '</span></details>';
  } else if (r.status === 'error') h += more;
  return h + '</span>';
}

function fmtDur(s) {
  if (s == null) return '-';
  s = Math.round(s);
  if (s >= 3600) return Math.floor(s / 3600) + 'h ' + Math.floor((s % 3600) / 60) + 'm';
  var m = Math.floor(s / 60), sec = s % 60;
  return m ? (m + 'm ' + sec + 's') : (sec + 's');
}

function sizeCell(r) {
  if (!r.length) return '-';
  var h = r.length.toLocaleString() + ' bp';
  // what polishing changed, under the recovered size (only when it changed anything, and
  // labelled, so it isn't read as differences from the design)
  if (r.subs != null && (r.subs || r.ins || r.del))
    h += '<div class="bc sub" title="Bases the read-guided polishing changed in the assembly (not differences from the design)">polish: ' +
      (r.ins || 0) + ' ins · ' + r.subs + ' sub · ' + (r.del || 0) + ' del</div>';
  return h;
}

// the % linearised cell (information only): the share and its interval, or why there is none
function linCell(r) {
  var l = r.linearised;
  if (!l) return '';
  return '<span title="' + escAttr(l.title) + '">' + escAttr(l.text) + '</span>' +
    (l.sub ? '<div class="bc sub">' + escAttr(l.sub) + '</div>' : '');
}

// ---- retention clock: time left before a run's results are auto-deleted ----
function fmtLeftShort(ms) {
  if (ms <= 0) return 'expiring';
  var d = Math.floor(ms / 86400000), h = Math.floor((ms % 86400000) / 3600000),
      m = Math.floor((ms % 3600000) / 60000);
  if (d >= 1) return d + 'd';
  if (h >= 1) return h + 'h';
  if (m >= 1) return m + 'm';
  return '<1m';
}
function fmtLeftLong(ms) {
  if (ms <= 0) return 'now';
  var d = Math.floor(ms / 86400000), h = Math.floor((ms % 86400000) / 3600000),
      m = Math.floor((ms % 3600000) / 60000);
  if (d >= 1) return d + ' day' + (d > 1 ? 's' : '') + (h ? ' ' + h + 'h' : '');
  if (h >= 1) return h + ' hour' + (h > 1 ? 's' : '') + (m ? ' ' + m + 'm' : '');
  return Math.max(1, m) + ' minute' + (m !== 1 ? 's' : '');
}
function updateClocks() {
  document.querySelectorAll('.rk-clock[data-expires]').forEach(function (el) {
    var dl = Date.parse(el.getAttribute('data-expires'));
    if (isNaN(dl)) return;
    var left = dl - Date.now();
    var input = el.getAttribute('data-kind') === 'input';   // 24h raw-input clock vs 7d results clock
    el.textContent = (input ? 'reads ' : 'results ') + fmtLeftShort(left);
    if (input) {
      el.title = left <= 0
        ? 'Raw reads are being removed now - re-run before they expire.'
        : 'Raw reads, kept for re-runs, are deleted in ' + fmtLeftLong(left) + '.';
    } else {
      el.title = left <= 0
        ? 'These results are being removed now.'
        : 'Results are deleted in ' + fmtLeftLong(left) + ' - download to keep them.';
    }
    el.setAttribute('aria-label', el.title);
    el.classList.toggle('soon', left > 0 && left < (input ? 3600000 : 86400000));  // input: soon < 1h
  });
}

function timeCell(r) {
  if (r.status === 'done') return fmtDur(r.elapsed);
  if (r.status === 'running') {
    var t = fmtDur(r.elapsed);
    if (r.eta != null) t += '<div class="eta">~' + fmtDur(r.eta) + ' left</div>';
    return t;
  }
  return '-';
}

var runWasActive = {};   // run id -> it still had samples to finish at the last poll

// segmented progress donut (done/running/queued/pending/error) for a run's summary cell
function drawDonut(svg, c) {
  var total = c.total || 0, r = 16, cx = 22, cy = 22, C = 2 * Math.PI * r, sw = 5;
  var segs = [['#1E8A5A', c.done], ['#0B6E64', c.running], ['#B7791F', c.queued],
              ['#C7D6D2', c.pending], ['#C0392B', c.error]];
  var s = '<circle cx="' + cx + '" cy="' + cy + '" r="' + r + '" fill="none" stroke="#EEF3F2" stroke-width="' + sw + '"/>';
  var off = 0;
  if (total > 0) {
    segs.forEach(function (g) {
      var v = g[1] || 0; if (v <= 0) return;
      var len = v / total * C;
      s += '<circle cx="' + cx + '" cy="' + cy + '" r="' + r + '" fill="none" stroke="' + g[0] +
        '" stroke-width="' + sw + '" stroke-dasharray="' + len.toFixed(2) + ' ' + (C - len).toFixed(2) +
        '" stroke-dashoffset="' + (-off).toFixed(2) + '" transform="rotate(-90 ' + cx + ' ' + cy + ')"/>';
      off += len;
    });
  }
  s += '<text x="' + cx + '" y="' + (cy + 0.5) + '" text-anchor="middle" dominant-baseline="middle" ' +
    'font-size="9" font-weight="700" fill="#12201E" font-family="system-ui">' + (c.done || 0) + '/' + total + '</text>';
  svg.innerHTML = s;
}

function initDonuts() {
  document.querySelectorAll('.rdonut').forEach(function (svg) {
    function g(k) { return parseInt(svg.getAttribute('data-' + k) || '0', 10); }
    drawDonut(svg, { done: g('done'), running: g('running'), queued: g('queued'),
                     pending: g('pending'), error: g('error'), total: g('total') });
  });
}

// A finished sample's check against the run's references (the same as _run_section's ref_cell).
// app._diff_brief: the most serious difference in a few words, "+N more", every one on hover
function diffBrief(rr) {
  var w = rr.differences || [];
  if (!w.length)
    return '<span class="mut yes">' + rr.n_differences + ' difference' + (rr.n_differences === 1 ? '' : 's') + '</span>';
  var tip = escAttr(w.join('\n'));
  var h = '<span class="mut yes dwords" title="' + tip + '">' + escAttr(w[0]) + '</span>';
  if (w.length > 1) h += ' <span class="dmore" title="' + tip + '">+' + (w.length - 1) + ' more</span>';
  return h;
}
// app._diff_key: what makes two samples' differences the same, for Group alike
function diffKey(rr) {
  if (!rr.aligned) return '?';
  if (!rr.n_differences) return '';
  return rr.difference_key || '?';
}

// app._edit_counts: the differences by kind, beside the identity
function editCounts(rr) {
  if (!rr.aligned || !rr.n_differences) return '';
  if (rr.insertions == null || rr.snps == null || rr.deletions == null) return '';
  return '<span class="ecount" title="Changes against the design: insertions, substitutions, ' +
    'deletions (a 10-base deletion counts once)">' + rr.insertions + ' ins · ' + rr.snps +
    ' sub · ' + rr.deletions + ' del</span> · ';
}

function refCell(rr, runId) {
  var sub;
  if (rr.aligned && rr.identity != null) {
    sub = rr.identity.toFixed(2) + '% · ' + editCounts(rr) + (rr.n_differences
      ? diffBrief(rr) : '<span class="mut no">no differences</span>');
  } else if (rr.status === 'no_alignment') {
    sub = '<span class="mut yes">doesn\'t align</span>';
  } else {
    sub = escAttr(String(rr.status || '').replace(/_/g, ' '));
  }
  // its alias names another design: a tube swap, or a mislabelled clone
  if (rr.intended) sub += ' · <span class="mut yes">named for ' + escAttr(rr.intended) + '</span>';
  var tip = (rr.mode === 'closest' && rr.n_references > 1) ? 'Closest of ' + rr.n_references + ' references'
    : 'The reference chosen for this sample';
  // the design's name opens every clone of it in the run, side by side
  var name = runId
    ? '<a class="mono" href="/runs/' + runId + '/design-clones?design=' + encodeURIComponent(rr.name) +
      '" title="Every clone of ' + escAttr(rr.name) + ' in this run, side by side">' + escAttr(rr.name) + '</a>'
    : '<span class="mono">' + escAttr(rr.name) + '</span>';
  return '<span class="refres" title="' + escAttr(tip) + '">' + name +
    '<span class="sub">' + sub + '</span></span>';
}

// services.reference_tally as app._ref_tally_text words it
function refTallyHtml(t) {
  var parts = [];
  (window.PV_REF_CLASSES || []).forEach(function (c) {
    var key = c[0], n = t[key] || 0;
    if (key !== 'identical' && !n) return;
    var cls = key === 'identical' ? 'ok' : ((key === 'differs' || key === 'no_match') && n) ? 'bad'
      : (key === 'identical_qc' || key === 'run_length' || key === 'read_errors') ? 'warn' : '';
    var words = n + ' ' + (n === 1 ? c[1] : c[2]);
    parts.push(cls ? '<span class="' + cls + '">' + words + '</span>' : words);
  });
  return parts.join(' · ');
}

// A cell rewritten only when its HTML changes, so a poll neither shuts an open "⋯" menu nor
// throws the keyboard focus out of it (to the page); focus goes back to the same control.
function _setCell(el, html) {
  if (!el || el.getAttribute('data-h') === html) return;
  var had = el.contains(document.activeElement) ? document.activeElement : null;
  var cls = had && had.className;
  el.innerHTML = html;
  el.setAttribute('data-h', html);
  if (had) {
    var back = (cls && el.querySelector('.' + String(cls).split(' ')[0])) || el.querySelector('button, a, summary');
    if (back) back.focus();
  }
}
// what a screen reader hears when a sample finishes or the run does (a polite live region)
function pvSay(text) {
  var live = document.getElementById('pv-live');
  if (!live) {
    live = document.createElement('div');
    live.id = 'pv-live'; live.className = 'vh';
    live.setAttribute('role', 'status'); live.setAttribute('aria-live', 'polite');
    document.body.appendChild(live);
  }
  live.textContent = '';
  setTimeout(function () { live.textContent = text; }, 50);
}
window.pvSay = pvSay;
function applyRows(rows) {
  var runTotal = {}, stats = {}, said = [];
  rows.forEach(function (r) {
    var s = document.getElementById('status-' + r.sample_id);
    if (s) {
      var was = s.dataset.status;
      if (was && was !== r.status && (r.status === 'done' || r.status === 'error'))
        said.push((r.alias || r.barcode) + ': ' + (r.status === 'error' ? 'error' : (r.verdict || 'done')));
      _setCell(s, pill(r)); s.dataset.status = r.status;   // dataset = the clean status (pill text has glyphs)
    }
    _setCell(document.getElementById('deliv-' + r.sample_id), delivCell(r));
    // the results' time left, once per run in its header (updateClocks() renders it)
    var rc = document.getElementById('rclock-' + r.run_id);
    if (rc) { if (r.expires) rc.setAttribute('data-expires', r.expires); else rc.removeAttribute('data-expires'); }
    _setCell(document.getElementById('size-' + r.sample_id), sizeCell(r));
    _setCell(document.getElementById('lin-' + r.sample_id), linCell(r));
    // the Reference column: once the sample is checked, the design, identity and verdict
    // (left alone on the configure screen, where it holds the design picker)
    var rf = document.getElementById('ref-' + r.sample_id);
    if (rf && r.ref && !rf.querySelector('select')) _setCell(rf, refCell(r.ref, r.run_id));
    var tr = s && s.closest('tr');
    if (tr && r.ref) { tr.setAttribute('data-ref', r.ref.name || ''); tr.setAttribute('data-dkey', diffKey(r.ref)); }
    _setCell(document.getElementById('time-' + r.sample_id), timeCell(r));
    // 24h raw-input expiry clock next to the barcode (updateClocks() renders it)
    var ic = document.getElementById('rinclk-' + r.run_id);
    if (ic) { if (r.input_expires) ic.setAttribute('data-expires', r.input_expires); else ic.removeAttribute('data-expires'); }
    if (r.elapsed) runTotal[r.run_id] = (runTotal[r.run_id] || 0) + r.elapsed;

    var rs = stats[r.run_id] || (stats[r.run_id] =
      { total: 0, done: 0, running: 0, queued: 0, pending: 0, error: 0, pass: 0, warn: 0, fail: 0,
        lensum: 0, lencount: 0, subsum: 0, inssum: 0, delsum: 0, statcount: 0 });
    rs.total++;
    if (r.status === 'running') rs.running++;
    else if (r.status === 'queued') rs.queued++;
    else if (r.status === 'error') rs.error++;
    else if (r.status === 'done') {
      rs.done++;
      if (r.verdict === 'PASS') rs.pass++; else if (r.verdict === 'WARN') rs.warn++; else if (r.verdict === 'FAIL') rs.fail++;
      if (r.length) { rs.lensum += r.length; rs.lencount++; }
      if (r.subs != null) { rs.subsum += r.subs; rs.inssum += (r.ins || 0); rs.delsum += (r.del || 0); rs.statcount++; }
    } else rs.pending++;
  });
  if (said.length) pvSay(said.slice(0, 5).join('. ') + (said.length > 5 ? '. And ' + (said.length - 5) + ' more.' : '.'));

  // the line above a run's table: how its samples compare with their references (the classes
  // come from the server, services.reference_class; the words from window.PV_REF_CLASSES)
  var tallies = {};
  rows.forEach(function (r) {
    if (!r.ref_class) return;
    var t = tallies[r.run_id] || (tallies[r.run_id] = {});
    t[r.ref_class] = (t[r.ref_class] || 0) + 1;
  });
  Object.keys(tallies).forEach(function (rid) {
    var el = document.querySelector('#reftally-' + rid + ' .rt-counts');
    if (el && window.PV_REF_CLASSES) el.innerHTML = refTallyHtml(tallies[rid]);
  });

  // the cross-contamination card: every mixed sample of the run, live from the poll
  var mixes = {}, sames = {}, seconds = {}, blanks = {};
  rows.forEach(function (r) {
    (mixes[r.run_id] = mixes[r.run_id] || []); if (r.second_plasmid) mixes[r.run_id].push(r);
    (seconds[r.run_id] = seconds[r.run_id] || []); if (r.second_text) seconds[r.run_id].push(r);
    (blanks[r.run_id] = blanks[r.run_id] || []); if (r.control_text) blanks[r.run_id].push(r);
    (sames[r.run_id] = sames[r.run_id] || []);
    if (r.same_group && sames[r.run_id].indexOf(r.same_group) < 0) sames[r.run_id].push(r.same_group);
  });
  Object.keys(mixes).forEach(function (rid) {
    var card = document.getElementById('xmix-' + rid), body = document.getElementById('xmix-rows-' + rid);
    if (!card || !body) return;
    card.style.display = (mixes[rid].length || sames[rid].length || seconds[rid].length ||
                          blanks[rid].length) ? '' : 'none';
    var named = function (r) {
      return '<a href="/samples/' + r.sample_id + '/report" target="_blank">' + escAttr(r.alias || r.barcode) + '</a>: ';
    };
    var b2 = document.getElementById('xsecond-rows-' + rid);
    if (b2) b2.innerHTML = (seconds[rid].length ? '<div class="xmix-sub">Second plasmids, assembled from the reads each sample\'s own plasmid leaves</div>' : '') +
      seconds[rid].map(function (r) {
        return '<div class="xmix-row">' + named(r) + escAttr(r.second_text) +
          (r.second_url ? ' <a class="xmix-tail" href="' + escAttr(r.second_url) + '">FASTA ↓</a>' : '') + '</div>';
      }).join('');
    var bb = document.getElementById('xblank-rows-' + rid);
    // the clean ones on one line (each one's counts on hover), any others in full
    var clean = blanks[rid].filter(function (r) { return r.verdict === 'PASS'; });
    if (bb) bb.innerHTML = (blanks[rid].length ? '<div class="xmix-sub">Blank wells</div>' : '') +
      (clean.length ? '<div class="xmix-row xclean">Clean: ' + clean.map(function (r) {
        return '<a href="/samples/' + r.sample_id + '/report" target="_blank" title="' + escAttr(r.control_text) + '">' +
          escAttr(r.alias || r.barcode) + '</a>'; }).join(', ') + ' (none above the level that would mean contamination)</div>' : '') +
      blanks[rid].filter(function (r) { return r.verdict !== 'PASS'; })
        .map(function (r) { return '<div class="xmix-row">' + named(r) + escAttr(r.control_text) + '</div>'; }).join('');
    var sb = document.getElementById('xsame-rows-' + rid);
    if (window.pvTips && body) setTimeout(function () { window.pvTips(body); }, 0);
    if (sb) sb.innerHTML = (sames[rid].length ? '<div class="xmix-sub">Same plasmid in more than one sample</div>' : '') +
      sames[rid].map(function (g) { return '<div class="xmix-row xsame">' + escAttr(g) + '</div>'; }).join('');
    body.innerHTML = mixes[rid].map(function (r) {
      var who = escAttr(r.alias || r.barcode) + (r.alias && r.alias !== r.barcode ? ' <span class="bc">(' + escAttr(r.barcode) + ')</span>' : '');
      var parts = (r.mix_summary || '').split(' · ');
      return '<div class="xmix-row"><a href="/samples/' + r.sample_id + '/report" target="_blank">' + who +
        '</a> contains <span class="xtip" data-tip="' + escAttr(r.mix_tip) + '" tabindex="0">' + escAttr(parts[0]) +
        '</span> <span class="xmix-tail">· ' + escAttr(parts[1] || '') + '</span></div>';
    }).join('');
  });

  Object.keys(runTotal).forEach(function (rid) {
    var el = document.getElementById('runtime-' + rid);
    if (el) el.textContent = fmtDur(runTotal[rid]);
  });

  // keep each run's minimised summary (cells + donut + legend) live from the poll
  Object.keys(stats).forEach(function (rid) {
    var rs = stats[rid];
    // the run's last sample just finished: a browser notification, if asked for (notify.js)
    var finished = rs.total > 0 && rs.running + rs.queued + rs.pending === 0;
    if (finished && runWasActive[rid] && window.pvNotify)
      pvNotify.done('run' + rid, 'PlasValidate: a run has finished',
                    rs.total + ' sample(s): ' + rs.pass + ' PASS, ' + rs.warn + ' WARN, ' + rs.fail + ' FAIL');
    runWasActive[rid] = !finished;
    var set = function (id, v) { var e = document.getElementById(id); if (e) e.textContent = v; };
    set('rsum-total-' + rid, rs.total);
    set('rsum-avg-' + rid, rs.lencount ? Math.round(rs.lensum / rs.lencount).toLocaleString() + ' bp' : '-');
    set('rsum-stats-' + rid, rs.statcount ? Math.round(rs.inssum / rs.statcount) + ' ins · ' +
      Math.round(rs.subsum / rs.statcount) + ' sub · ' + Math.round(rs.delsum / rs.statcount) + ' del' : '');
    set('leg-done-' + rid, rs.done); set('leg-run-' + rid, rs.running); set('leg-q-' + rid, rs.queued);
    set('leg-p-' + rid, rs.pending); set('leg-err-' + rid, rs.error);
    var qc = document.getElementById('rsum-qc-' + rid);
    if (qc) qc.innerHTML = '<span class="qp">' + rs.pass + ' ✓</span> <span class="qw">' + rs.warn +
      ' ⚠</span> <span class="qf">' + rs.fail + ' ✗</span>';
    var donut = document.getElementById('donut-' + rid);
    if (donut) drawDonut(donut, rs);
  });
  reapplySorts();   // keep an active column sort correct as statuses/sizes/times change

  // On the console, drop any run section whose run no longer exists in the poll (it was
  // reaped by retention or deleted) so it disappears without a manual refresh.
  if (document.getElementById('sum')) {
    var seen = {};
    rows.forEach(function (r) { seen[r.run_id] = 1; });
    document.querySelectorAll('.runsec').forEach(function (sec) {
      if (!seen[sec.id.replace('runsec-', '')]) sec.remove();
    });
  }
  updateClocks();
}

// Compare (#25): two ticked samples, of one run or of two, side by side. A banner offers it
// once exactly two are ticked anywhere on the page, or says why they can't be compared.
function _cmpBanner() {
  var b = document.getElementById('cmpbanner');
  if (!b) {
    b = document.createElement('div');
    b.id = 'cmpbanner';
    b.className = 'cmpbanner';
    b.setAttribute('role', 'status');
    b.innerHTML = '<span class="cmpb-text"></span><a class="btn cmpb-go" href="#">Compare →</a>';
    document.body.appendChild(b);
  }
  return b;
}
function _cmpWhy(cb) {
  var tr = cb.closest('tr'), name = cb.getAttribute('data-name') || 'this sample';
  if (cb.getAttribute('data-blank')) return name + ' is a blank well';
  var st = tr && tr.querySelector('td[data-status]');
  var status = st ? st.getAttribute('data-status') : '';
  if (status !== 'done') return name + " hasn't finished";
  var size = tr.querySelector('td[id^="size-"]');
  if (size && size.textContent.trim().charAt(0) === '-') return name + ' has no delivered sequence';
  return '';
}
function _cmpUpdate() {
  var ticked = Array.prototype.slice.call(document.querySelectorAll('.rowcb:checked'));
  var b = _cmpBanner();
  if (ticked.length !== 2) { b.classList.remove('on'); return; }
  // next in the keyboard order after the table it was ticked in (it is drawn fixed at the foot)
  var wrap = ticked[1].closest('table');
  if (wrap && wrap.nextSibling !== b) wrap.parentNode.insertBefore(b, wrap.nextSibling);
  var why = ticked.map(_cmpWhy).filter(Boolean);
  var names = ticked.map(function (cb) { return cb.getAttribute('data-name'); });
  var go = b.querySelector('.cmpb-go'), text = b.querySelector('.cmpb-text');
  var two = ticked[0].getAttribute('data-run') !== ticked[1].getAttribute('data-run');
  text.textContent = why.length ? ("Can't compare: " + why.join('; ') + '.')
    : 'Compare ' + names[0] + ' and ' + names[1] + (two ? ', from two runs' : '') + '?';
  go.classList.toggle('off', why.length > 0);
  go.setAttribute('aria-disabled', why.length ? 'true' : 'false');
  go.href = why.length ? '#' : '/compare?a=' + ticked[0].value + '&b=' + ticked[1].value;
  // above the cookie notice while it shows (both sit at the foot of the page)
  var c = document.getElementById('cookie-consent');
  b.style.bottom = (c && getComputedStyle(c).display !== 'none') ? (c.offsetHeight + 30) + 'px' : '';
  b.classList.add('on');
}
// on a phone the cross-check card starts folded: its heading says it is there
if (window.matchMedia && window.matchMedia('(max-width:680px)').matches)
  document.querySelectorAll('details.xmix').forEach(function (d) { d.open = false; });
// made empty at once, so a screen reader announces its first words (a live region that
// appears already filled is often read out late or not at all)
if (document.querySelector('.rowcb')) _cmpBanner();
document.addEventListener('change', function (e) {
  // after Select all has ticked the rows (its handler comes later)
  if (e.target.matches && e.target.matches('.rowcb, .selall')) setTimeout(_cmpUpdate, 0);
});
document.addEventListener('click', function (e) {
  var go = e.target.closest('.cmpb-go');
  if (go && go.classList.contains('off')) e.preventDefault();
});

// the Deliverables "⋯" menu: one open at a time; a click elsewhere or Esc shuts it
document.addEventListener('click', function (e) {
  var mine = e.target.closest('details.dlmore');
  document.querySelectorAll('details.dlmore[open]').forEach(function (d) { if (d !== mine) d.open = false; });
  if (mine && e.target.closest('.dlmenu a')) setTimeout(function () { mine.open = false; }, 1600);
});
// The run table scrolls sideways in .tblwrap, which also clips anything below its edge, so an
// open menu is placed fixed from its "⋯" (outside the clip), and upward when there's more room
// above than below: on a one- or two-sample run, or the last rows of any run, it was cut off.
function _placeDlmenu(d) {
  var m = d.querySelector('.dlmenu');
  if (!m) return;
  var b = d.querySelector('summary').getBoundingClientRect();
  var vh = window.innerHeight, vw = document.documentElement.clientWidth;
  var h = m.offsetHeight, w = m.offsetWidth;
  var below = vh - b.bottom - 8, above = b.top - 8;
  var top = (h <= below || below >= above) ? b.bottom + 4 : b.top - 4 - h;
  m.style.top = Math.max(4, Math.min(top, vh - h - 4)) + 'px';
  m.style.left = Math.max(4, Math.min(b.right - w, vw - w - 4)) + 'px';
}
function _placeOpenDlmenus() {
  document.querySelectorAll('details.dlmore[open]').forEach(_placeDlmenu);
}
// 'toggle' doesn't bubble, so it is caught on the way down
document.addEventListener('toggle', function (e) {
  if (e.target.matches && e.target.matches('details.dlmore') && e.target.open) _placeDlmenu(e.target);
}, true);
window.addEventListener('resize', _placeOpenDlmenus);
document.addEventListener('scroll', _placeOpenDlmenus, true);   // the page, or the table sideways
document.addEventListener('keydown', function (e) {
  if (e.key !== 'Escape') return;
  document.querySelectorAll('details.dlmore[open]').forEach(function (d) {
    var had = d.contains(document.activeElement);
    d.open = false;
    if (had) d.querySelector('summary').focus();
  });
});

// expand / collapse a run section (chevron in the header)
document.addEventListener('click', function (e) {
  var t = e.target.closest('.rtoggle');
  if (!t) return;
  var sec = document.getElementById('runsec-' + t.getAttribute('data-run'));
  if (sec) t.setAttribute('aria-expanded', sec.classList.toggle('collapsed') ? 'false' : 'true');
});

// "Share" on a finished report: copy that ONE report's /r/<public_id> link (absolute, so it
// works behind any host) to the clipboard. The token addresses a single report - it never
// exposes a sibling sample or a run-wide listing.
document.addEventListener('click', function (e) {
  var t = e.target.closest('.sharebtn');
  if (!t) return;
  e.preventDefault();
  var url = window.location.origin + t.getAttribute('data-share');
  var label = t.textContent;
  var done = function () { t.textContent = 'Copied'; pvSay('Link copied'); setTimeout(function () { t.textContent = label; }, 1500); };
  if (navigator.clipboard && navigator.clipboard.writeText) {
    navigator.clipboard.writeText(url).then(done, function () {
      try { window.prompt('Copy this report\'s share link:', url); } catch (err) {}
    });
  } else {
    try { window.prompt('Copy this report\'s share link:', url); } catch (err) {}
  }
});

// error popup - click an "Error" pill to read the failure message
// (a dialog: focus moves into it, Tab stays in it, Esc closes it and focus goes back)
var _modalFrom = null;
function _closeErrModal() {
  var ov = document.getElementById('pv-modal');
  if (!ov || ov.style.display === 'none') return;
  ov.style.display = 'none';
  if (_modalFrom && document.contains(_modalFrom)) _modalFrom.focus();
  _modalFrom = null;
}
function showErrModal(title, text) {
  var ov = document.getElementById('pv-modal');
  if (!ov) {
    ov = document.createElement('div'); ov.id = 'pv-modal'; ov.className = 'pv-modal';
    ov.setAttribute('role', 'dialog'); ov.setAttribute('aria-modal', 'true');
    ov.setAttribute('aria-labelledby', 'pv-modal-t');
    ov.innerHTML = '<div class="pv-modal-box"><div class="pv-modal-h"><b class="pv-modal-t" id="pv-modal-t"></b>' +
      '<button type="button" class="pv-modal-x" aria-label="Close">×</button></div><pre class="pv-modal-b" tabindex="0"></pre></div>';
    document.body.appendChild(ov);
    ov.addEventListener('click', function (e) { if (e.target === ov || e.target.classList.contains('pv-modal-x')) _closeErrModal(); });
    ov.addEventListener('keydown', function (e) {
      if (e.key === 'Escape') { e.preventDefault(); _closeErrModal(); return; }
      if (e.key !== 'Tab') return;
      var x = ov.querySelector('.pv-modal-x'), pre = ov.querySelector('.pv-modal-b');
      if (e.shiftKey && document.activeElement === x) { e.preventDefault(); pre.focus(); }
      else if (!e.shiftKey && document.activeElement === pre) { e.preventDefault(); x.focus(); }
    });
  }
  ov.querySelector('.pv-modal-t').textContent = title || 'Error';
  ov.querySelector('.pv-modal-b').textContent = text || '(no error message recorded)';
  _modalFrom = document.activeElement;
  ov.style.display = 'flex';
  ov.querySelector('.pv-modal-x').focus();
}
document.addEventListener('click', function (e) {
  var p = e.target.closest('.err-pill');
  if (!p) return;
  showErrModal('Pipeline error', p.getAttribute('data-err') || '');
});

// force-kill one sample's pipeline run (per barcode); the poll picks up the new status
document.addEventListener('click', function (e) {
  var b = e.target.closest('.killbtn');
  if (!b) return;
  if (!confirm('Force-kill this pipeline run? It terminates the assembler/polisher process for this barcode.')) return;
  var id = b.getAttribute('data-sample');
  b.disabled = true;
  fetch('/samples/' + id + '/force-kill', { method: 'POST' })
    .then(function (r) { return r.json(); })
    .then(function (d) { if (!d.ok) { alert(d.error || 'force-kill failed'); b.disabled = false; } })
    .catch(function () { b.disabled = false; });
});

// ---- sortable columns (per run table) ------------------------------------
function _parseDur(s) {
  if (!s || s.indexOf('-') >= 0) return null;
  var h = /(\d+)\s*h/.exec(s), m = /(\d+)\s*m/.exec(s), sec = /(\d+)\s*s/.exec(s);
  if (!h && !m && !sec) return null;
  return (h ? +h[1] * 3600 : 0) + (m ? +m[1] * 60 : 0) + (sec ? +sec[1] : 0);
}
function _statusRank(td) {
  if (!td) return 99;
  if (td.querySelector('.sp-ring')) return 0;                 // running
  var t = td.textContent.trim().toLowerCase();
  var order = ['running', 'queued', 'pending', 'error', 'pass', 'warn', 'fail', 'done'];
  for (var i = 0; i < order.length; i++) if (t.indexOf(order[i]) >= 0) return i;
  return 98;
}
function _cellVal(tr, idx, type) {
  var td = tr.cells[idx]; if (!td) return null;
  var s = td.textContent.trim();
  if (type === 'num') { var m = s.replace(/[,\s]/g, '').match(/\d+/); return m ? parseInt(m[0], 10) : null; }
  if (type === 'time') return _parseDur(s);
  if (type === 'status') return _statusRank(td);
  return s.toLowerCase();
}
function sortRows(table, idx, type, dir) {
  var tb = table.tBodies[0]; if (!tb) return;
  var rows = Array.prototype.slice.call(tb.rows);
  rows.sort(function (a, b) {
    var va = _cellVal(a, idx, type), vb = _cellVal(b, idx, type);
    var na = (va == null || va !== va), nb = (vb == null || vb !== vb);   // unknowns last
    if (na && nb) return 0; if (na) return 1; if (nb) return -1;
    if (va < vb) return dir === 'asc' ? -1 : 1;
    if (va > vb) return dir === 'asc' ? 1 : -1;
    return 0;
  });
  rows.forEach(function (r) { tb.appendChild(r); });
}
// Group alike: the samples checked against the same design together (designs by name, the
// samples without one last), and within a design the ones carrying the same changes: those
// matching it first, then the biggest set of clones with the same changes. A sample whose
// check predates the stored changes ('?') stands alone. Pressed again: the usual order.
function _rowIndex(tr) { return parseInt(tr.getAttribute('data-i'), 10) || 0; }
// A line above each design's group of two or more, opening them side by side (#38)
function _dropHeads(tb) {
  Array.prototype.slice.call(tb.querySelectorAll('tr.ghead')).forEach(function (h) { h.remove(); });
}
function _groupHead(table, ref, n) {
  var sec = table.closest('.runsec'), rid = sec ? sec.id.replace('runsec-', '') : '';
  var tr = document.createElement('tr'), td = document.createElement('td');
  tr.className = 'ghead';
  td.colSpan = (table.tHead && table.tHead.rows[0]) ? table.tHead.rows[0].cells.length : 1;
  td.innerHTML = '<span class="mono">' + escAttr(ref) + '</span>: ' + n + ' clones · ' +
    '<a href="/runs/' + escAttr(rid) + '/design-clones?design=' + encodeURIComponent(ref) +
    '">Compare these ' + n + ' →</a>';
  tr.appendChild(td);
  return tr;
}
function groupRows(table) {
  var tb = table.tBodies[0]; if (!tb) return;
  _dropHeads(tb);
  var rows = Array.prototype.slice.call(tb.rows), size = {}, per = {};
  function key(tr) {
    var ref = tr.getAttribute('data-ref'), dk = tr.getAttribute('data-dkey');
    if (ref == null) return null;
    return ref + '\u0001' + (dk === '?' ? '?' + _rowIndex(tr) : dk);
  }
  rows.forEach(function (tr) {
    var k = key(tr); if (k != null) size[k] = (size[k] || 0) + 1;
    var ref = tr.getAttribute('data-ref');
    if (ref != null && tr.getAttribute('data-dkey') !== '?') per[ref] = (per[ref] || 0) + 1;
  });
  rows.sort(function (a, b) {
    var ka = key(a), kb = key(b);
    if ((ka == null) !== (kb == null)) return ka == null ? 1 : -1;
    if (ka != null && ka !== kb) {
      var ra = a.getAttribute('data-ref'), rb = b.getAttribute('data-ref');
      if (ra !== rb) return ra.localeCompare(rb, undefined, { numeric: true });
      var ea = a.getAttribute('data-dkey') === '', eb = b.getAttribute('data-dkey') === '';
      if (ea !== eb) return ea ? -1 : 1;
      if (size[ka] !== size[kb]) return size[kb] - size[ka];
      return ka < kb ? -1 : 1;
    }
    return _rowIndex(a) - _rowIndex(b);
  });
  var prev;
  rows.forEach(function (tr) {
    var k = key(tr);
    tr.classList.toggle('gstart', prev !== undefined && k !== prev);
    tr.classList.toggle('dstart', prev !== undefined && k !== prev &&
      (k == null || prev == null || k.split('\u0001')[0] !== prev.split('\u0001')[0]));
    var ref = tr.getAttribute('data-ref');
    if (ref != null && (prev === undefined || prev == null || prev.split('\u0001')[0] !== ref) && per[ref] > 1)
      tb.appendChild(_groupHead(table, ref, per[ref]));
    prev = k;
    tb.appendChild(tr);
  });
}
function ungroupRows(table) {
  var tb = table.tBodies[0]; if (!tb) return;
  _dropHeads(tb);
  var rows = Array.prototype.slice.call(tb.rows);
  rows.sort(function (a, b) { return _rowIndex(a) - _rowIndex(b); });
  rows.forEach(function (tr) { tr.classList.remove('gstart', 'dstart'); tb.appendChild(tr); });
}
function _setGrouped(btn, on) {
  var sec = document.getElementById('runsec-' + btn.getAttribute('data-run'));
  var table = sec && sec.querySelector('table.tbl');
  if (!table) return;
  btn.classList.toggle('on', on);
  btn.setAttribute('aria-pressed', on ? 'true' : 'false');
  if (on) {
    table.setAttribute('data-grouped', '1');
    table.querySelectorAll('th.sortable').forEach(function (x) {
      x.removeAttribute('data-dir'); x.removeAttribute('aria-sort'); x.classList.remove('sortasc', 'sortdesc');
    });
    groupRows(table);
  } else {
    table.removeAttribute('data-grouped');
    ungroupRows(table);
  }
}
document.addEventListener('click', function (e) {
  var b = e.target.closest('.groupbtn');
  if (b) _setGrouped(b, !b.classList.contains('on'));
});

// ---- the plate map (#15): the run's samples as a 96-well plate, each well's verdict and
// design, drawn from the table's own rows (so it is as live as they are). Barcode N goes in the
// Nth well, down each column as the 96-barcode kits' plates are laid out (A1, B1 ... H1, A2),
// or along each row; the choice is kept in this browser.
var PLATE_ROWS = 'ABCDEFGH';
function _plateOrder() { try { return localStorage.getItem('pv-plate-order') || 'col'; } catch (e) { return 'col'; } }
function _well(n, order) {
  var i = n - 1;
  return order === 'row' ? PLATE_ROWS.charAt(Math.floor(i / 12)) + (i % 12 + 1)
                         : PLATE_ROWS.charAt(i % 8) + (Math.floor(i / 8) + 1);
}
function drawPlate(runId) {
  var box = document.getElementById('plate-' + runId), sec = document.getElementById('runsec-' + runId);
  var table = sec && sec.querySelector('table.runtbl');
  if (!box || !table || box.hidden) return;
  var order = _plateOrder(), at = {}, designs = {}, off = 0;
  Array.prototype.forEach.call(table.tBodies[0].rows, function (tr) {
    if (!tr.hasAttribute('data-i')) return;
    var bc = tr.querySelector('td.al .bc'), m = bc && /barcode0*(\d+)/i.exec(bc.textContent);
    var n = m ? parseInt(m[1], 10) : 0;
    if (!n || n > 96) { off++; return; }
    var st = tr.querySelector('td.c-status'), pl = st && st.querySelector('.pl');
    var status = st ? st.getAttribute('data-status') : '';
    var v = !pl ? 'pend' : pl.classList.contains('pass') ? 'pass' : pl.classList.contains('warn') ? 'warn'
          : pl.classList.contains('fail') ? 'fail' : status === 'running' ? 'run' : 'pend';
    var ref = tr.getAttribute('data-ref') || '';
    if (ref) designs[ref] = (designs[ref] || 0) + 1;
    var ev = tr.querySelector('td.al .ev');
    at[_well(n, order)] = { id: tr.id, name: ev ? ev.textContent.trim() : 'barcode' + n, n: n, v: v, ref: ref,
      text: pl ? pl.firstChild.textContent.trim() : status, mix: !!(st && st.querySelector('.mixflag')),
      best: !!(st && st.querySelector('.bestflag')), blank: !!tr.querySelector('.ctlflag') };
  });
  var names = Object.keys(designs).sort(function (a, b) { return a.localeCompare(b, undefined, { numeric: true }); });
  var num = {}; names.forEach(function (d, i) { num[d] = i + 1; });
  var h = '<div class="platebar"><b>Plate</b> <label class="hint">wells filled <select class="plateorder" aria-label="How barcodes fill the plate">' +
    '<option value="col"' + (order === 'col' ? ' selected' : '') + '>down each column (A1, B1 … H1, A2)</option>' +
    '<option value="row"' + (order === 'row' ? ' selected' : '') + '>along each row (A1, A2 … A12, B1)</option></select></label></div>';
  h += '<div class="pgrid" role="grid" aria-label="Plate map"><span></span>';
  for (var c = 1; c <= 12; c++) h += '<span class="pcol" aria-hidden="true">' + c + '</span>';
  for (var r = 0; r < 8; r++) {
    h += '<span class="prow" aria-hidden="true">' + PLATE_ROWS.charAt(r) + '</span>';
    for (c = 1; c <= 12; c++) {
      var w = PLATE_ROWS.charAt(r) + c, x = at[w];
      if (!x) { h += '<div class="well wempty" title="' + w + ': no sample"></div>'; continue; }
      var tip = w + ' · barcode' + (x.n < 10 ? '0' : '') + x.n + ' · ' + x.name + ' · ' + (x.text || x.v) +
        (x.ref ? ' · ' + x.ref : '') + (x.mix ? ' · MIX' : '') + (x.best ? ' · best clone' : '') + (x.blank ? ' · blank well' : '');
      h += '<a class="well v-' + x.v + (x.mix ? ' mix' : '') + '" href="#' + x.id + '" data-ref="' + escAttr(x.ref) +
        '" title="' + escAttr(tip) + '" aria-label="' + escAttr(tip) + '">' +
        (x.blank ? 'B' : (x.ref ? num[x.ref] : '')) + (x.best ? '<i class="wbest" aria-hidden="true">★</i>' : '') + '</a>';
    }
  }
  h += '</div><div class="pleg">' + names.map(function (d) {
    return '<button type="button" class="plegd" data-ref="' + escAttr(d) + '"><b>' + num[d] + '</b> ' + escAttr(d) +
      ' <span class="hint">' + designs[d] + '</span></button>';
  }).join('') + '<span class="plegv"><i class="well v-pass"></i>PASS <i class="well v-warn"></i>WARN <i class="well v-fail"></i>FAIL ' +
    '<i class="well v-run"></i>running <i class="well v-pend"></i>to come</span></div>' +
    (off ? '<p class="hint">' + off + ' sample' + (off === 1 ? ' is' : 's are') + ' not on the plate: no barcode number from 1 to 96.</p>' : '');
  if (box.getAttribute('data-h') !== h) { box.innerHTML = h; box.setAttribute('data-h', h); }
}
document.addEventListener('click', function (e) {
  var b = e.target.closest('.platebtn');
  if (!b) return;
  var box = document.getElementById('plate-' + b.getAttribute('data-run'));
  if (!box) return;
  box.hidden = !box.hidden;
  b.classList.toggle('on', !box.hidden);
  b.setAttribute('aria-pressed', box.hidden ? 'false' : 'true');
  drawPlate(b.getAttribute('data-run'));
});
document.addEventListener('change', function (e) {
  if (!e.target.classList || !e.target.classList.contains('plateorder')) return;
  try { localStorage.setItem('pv-plate-order', e.target.value); } catch (err) {}
  var box = e.target.closest('.plate');
  if (box) drawPlate(box.id.replace('plate-', ''));
});
// /runs/<id>#plate opens with the plate shown (a link to a run's plate)
if (location.hash === '#plate') document.querySelectorAll('.platebtn').forEach(function (b) { b.click(); });
// a design in the key lights its wells (hover or keyboard focus)
['mouseover', 'focusin', 'mouseout', 'focusout'].forEach(function (ev) {
  document.addEventListener(ev, function (e) {
    var k = e.target.closest && e.target.closest('.plegd');
    if (!k) return;
    var on = ev === 'mouseover' || ev === 'focusin', box = k.closest('.plate');
    box.classList.toggle('pick', on);
    box.querySelectorAll('.well[data-ref]').forEach(function (w) {
      w.classList.toggle('lit', on && w.getAttribute('data-ref') === k.getAttribute('data-ref'));
    });
  });
});

function reapplySorts() {
  // Don't re-sort (which detaches/re-appends rows) while an inline editor is open, or the
  // 1.5s poll would blur and auto-commit it mid-edit. Resumes on the next poll once closed.
  if (document.querySelector('.editin')) return;
  document.querySelectorAll('table.tbl').forEach(function (t) {
    if (t.getAttribute('data-grouped')) { groupRows(t); return; }
    var th = t.querySelector('th.sortable[data-dir]');
    if (th) sortRows(t, th.cellIndex, th.getAttribute('data-sort'), th.getAttribute('data-dir'));
  });
}
document.addEventListener('click', function (e) {
  var th = e.target.closest('th.sortable');
  if (!th) return;
  var table = th.closest('table');
  if (table.getAttribute('data-grouped')) {
    var gb = document.querySelector('.groupbtn[data-run="' + (table.closest('.runsec') || { id: '' }).id.replace('runsec-', '') + '"]');
    table.removeAttribute('data-grouped');
    if (table.tBodies[0]) _dropHeads(table.tBodies[0]);
    table.querySelectorAll('tr.gstart, tr.dstart').forEach(function (tr) { tr.classList.remove('gstart', 'dstart'); });
    if (gb) { gb.classList.remove('on'); gb.setAttribute('aria-pressed', 'false'); }
  }
  var dir = th.getAttribute('data-dir') === 'asc' ? 'desc' : 'asc';
  table.querySelectorAll('th.sortable').forEach(function (x) {
    x.removeAttribute('data-dir'); x.removeAttribute('aria-sort'); x.classList.remove('sortasc', 'sortdesc');
  });
  th.setAttribute('data-dir', dir);
  th.setAttribute('aria-sort', dir === 'asc' ? 'ascending' : 'descending');
  th.classList.add(dir === 'asc' ? 'sortasc' : 'sortdesc');
  sortRows(table, th.cellIndex, th.getAttribute('data-sort'), dir);
});

// each sortable header's words in a button, so the keyboard can sort too (Enter or Space)
document.querySelectorAll('th.sortable').forEach(function (th) {
  if (th.querySelector('.thsort')) return;
  var b = document.createElement('button');
  b.type = 'button'; b.className = 'thsort';
  while (th.firstChild) b.appendChild(th.firstChild);
  th.appendChild(b);
});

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

// Only the runs on the page; every 1.5 s while something is queued or running, every 15 s
// otherwise, and not at all while the tab is hidden (it catches up the moment it is shown).
var pollTimer = null;
function pollRuns() {
  var ids = [];
  document.querySelectorAll('.runsec').forEach(function (sec) { ids.push(sec.id.replace('runsec-', '')); });
  return ids.length ? ids.join(',') : 'none';
}
function schedulePoll(ms) {
  clearTimeout(pollTimer);
  pollTimer = document.hidden ? null : setTimeout(poll, ms);
}
function poll() {
  fetch('/api/jobs?runs=' + pollRuns(), { cache: 'no-store' })
    .then(function (r) { return r.json(); })
    .then(function (d) {
      var rows = d.rows || [], s = d.summary || {};
      applyRows(rows); applySummary(d.summary);
      document.querySelectorAll('.plate:not([hidden])').forEach(function (p) { drawPlate(p.id.replace('plate-', '')); });
      var busy = (s.running || 0) + (s.pending || 0) > 0 || rows.some(function (r) {
        return r.status === 'running' || r.status === 'queued';   // a draft's rows are pending
      });
      schedulePoll(busy ? 1500 : 15000);
    })
    .catch(function () { schedulePoll(2500); });
}
document.addEventListener('visibilitychange', function () {
  if (!document.hidden) { clearTimeout(pollTimer); poll(); }
});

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
  } else if (e.target.classList.contains('rowctl')) {
    // The configure screen's "blank well" box: saved at once (the sample hasn't run yet).
    var cb = e.target, cid = cb.getAttribute('data-sample'), cbody = new URLSearchParams();
    if (cb.checked) cbody.set('blank', '1');
    fetch('/samples/' + cid + '/set-role', { method: 'POST', body: cbody })
      .then(function (r) { if (!r.ok) cb.checked = !cb.checked; })
      .catch(function () { cb.checked = !cb.checked; });
  } else if (e.target.classList.contains('rowref')) {
    // The configure screen's per-sample design: saved at once (the sample hasn't run yet).
    var rsel = e.target, rid = rsel.getAttribute('data-sample');
    var rprev = rsel.getAttribute('data-prev') || 'closest';
    var rbody = new URLSearchParams();
    rbody.set('reference', rsel.value);
    rsel.classList.remove('err', 'saved');
    rsel.classList.add('saving');
    fetch('/samples/' + rid + '/set-reference', { method: 'POST', body: rbody })
      .then(function (r) {
        rsel.classList.remove('saving');
        if (!r.ok) { rsel.classList.add('err'); rsel.value = rprev; return; }
        rsel.setAttribute('data-prev', rsel.value);
        rsel.classList.add('saved');
        setTimeout(function () { rsel.classList.remove('saved'); }, 900);
      })
      .catch(function () { rsel.classList.remove('saving'); rsel.classList.add('err'); rsel.value = rprev; });
  } else if (e.target.classList.contains('rowcfg')) {
    // Inline per-sample configuration. If the sample has already STARTED a report
    // (running or done), changing config prompts a rerun; declining reverts to the
    // config it ran on. A queued/pending sample just picks up the new config on its
    // own (the worker reads config at job start), so it saves silently.
    var sel = e.target, id = sel.getAttribute('data-sample');
    var prev = sel.getAttribute('data-prev') || '';
    var cell = document.getElementById('status-' + id);
    var t = cell ? (cell.dataset.status || '') : '';   // clean status, not the glyph-laden pill text
    var started = t === 'running' || t === 'done';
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

// Inline alias / approx-size editing (hover pencil). Alias is a label → saved always;
// if the sample has already run, we offer a rerun so the alias-named files regenerate.
// Approx size after a run needs a rerun to take effect, so a declined prompt reverts and
// does NOT save (as asked). A not-yet-run sample just saves silently.
function _started(id) {
  // "Already run" = running or done. A queued/pending/errored sample hasn't produced a
  // result yet (the worker reads config + size at job start), so an edit saves silently.
  var c = document.getElementById('status-' + id);
  var t = c ? (c.dataset.status || '') : '';   // clean status, not the glyph-laden pill text
  return t === 'running' || t === 'done';
}

function renderApprox(ev, raw) {
  if (raw && /^\d+$/.test(raw)) ev.textContent = Number(raw).toLocaleString();
  else ev.innerHTML = '<span class="predict">predict</span>';
}

function editPost(url, body, editable, onOk) {
  editable.classList.add('saving'); editable.classList.remove('err', 'saved');
  fetch(url, { method: 'POST', body: body })
    .then(function (r) { return r.json().then(function (d) { return { ok: r.ok, d: d }; }); })
    .then(function (res) {
      editable.classList.remove('saving');
      if (!res.ok || !res.d.ok) { editable.classList.add('err'); alert((res.d && res.d.error) || 'save failed'); return; }
      onOk(res.d);
      editable.classList.add('saved');
      setTimeout(function () { editable.classList.remove('saved'); }, 900);
    })
    .catch(function () { editable.classList.remove('saving'); editable.classList.add('err'); });
}

function commitAlias(id, val, ev, orig) {
  val = val.trim();
  if (!val) { ev.innerHTML = orig; return; }             // empty = cancel
  var body = new URLSearchParams(); body.set('alias', val);
  if (_started(id) && confirm('Rerun this sample so its files regenerate with the new alias “' + val + '”?'))
    body.set('rerun', '1');
  editPost('/samples/' + id + '/set-alias', body, ev.parentNode, function (d) { ev.textContent = d.alias || val; });
}

function commitApprox(id, raw, ev, orig) {
  raw = (raw || '').replace(/[,\s]/g, '');
  if (raw && !/^\d+$/.test(raw)) { alert('Size must be a whole number (bp).'); ev.innerHTML = orig; return; }
  var body = new URLSearchParams(); body.set('approx_size', raw);
  if (_started(id)) {
    if (!confirm('This sample has already run. Rerun it with the new expected size? '
        + 'The size is only saved if you rerun.')) { ev.innerHTML = orig; return; }   // decline → don't save
    body.set('rerun', '1');
  }
  editPost('/samples/' + id + '/set-approx', body, ev.parentNode, function () { renderApprox(ev, raw); });
}

function startEdit(editable) {
  var field = editable.getAttribute('data-field'), id = editable.getAttribute('data-sample');
  var ev = editable.querySelector('.ev');
  if (!ev || editable.querySelector('.editin')) return;
  var orig = ev.innerHTML;
  var cur = field === 'approx' ? ev.textContent.replace(/[^\d]/g, '') : ev.textContent.trim();
  var inp = document.createElement('input');
  inp.className = 'editin' + (field === 'alias' ? ' al' : '');
  inp.setAttribute('aria-label', field === 'alias' ? 'Alias' : 'Expected size in bp (blank to predict)');
  inp.value = cur;
  if (field === 'approx') { inp.setAttribute('inputmode', 'numeric'); inp.placeholder = 'predict'; }
  ev.style.display = 'none';
  editable.insertBefore(inp, ev.nextSibling);
  inp.focus(); inp.select();
  var done = false;
  function finish(commit) {
    if (done) return; done = true;
    var v = inp.value; inp.remove(); ev.style.display = '';
    if (commit) { if (field === 'alias') commitAlias(id, v, ev, orig); else commitApprox(id, v, ev, orig); }
  }
  inp.addEventListener('keydown', function (e) {
    if (e.key === 'Enter') { e.preventDefault(); finish(true); }
    else if (e.key === 'Escape') { e.preventDefault(); finish(false); }
  });
  inp.addEventListener('blur', function () { finish(true); });
}

document.addEventListener('click', function (e) {
  var b = e.target.closest('.editbtn');
  if (!b) return;
  e.preventDefault();
  startEdit(b.closest('.editable'));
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

initDonuts();   // initial paint
updateClocks(); setInterval(updateClocks, 60000);   // retention countdown, refreshed each minute
poll();
