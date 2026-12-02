/* PlasValidate 1.3.5: the QC ring's and the Validation pill's popovers on the run pages.
   Any element with data-pop (JSON) opens one: on hover, on keyboard focus, and on a tap or
   click, which keeps it open (for phones, and to reach its link). Escape or a click outside
   closes it. Delegated from the document, so cells the console poll redraws work
   without wiring. The same file serves the owner's run page, the dashboard and the share page. */
(function () {
  'use strict';
  function esc(s) {
    return String(s == null ? '' : s).replace(/&/g, '&amp;').replace(/</g, '&lt;')
      .replace(/>/g, '&gt;').replace(/"/g, '&quot;');
  }
  var STATE = { pass: 'PASS', warn: 'WARN', fail: 'FAIL' };
  var VCLS = { MATCH: 'pass', DIFFERS: 'info', PARTIAL: 'warn', NO_MATCH: 'fail', NOT_COMPARED: 'na' };

  // QC: each step with its state and why
  function qcHtml(d) {
    var rows = (d.steps || []).map(function (st) {
      var why = st.reasons && st.reasons.length
        ? st.reasons.map(function (r) { return '<div>' + esc(r) + '</div>'; }).join('')
        : '<span class="pp-ok">all checks passed</span>';
      return '<tr><td><i class="pp-dot ' + esc(st.state) + '"></i>' + esc(st.label) + '</td>' +
        '<td><span class="pl ' + esc(st.state) + '">' + (STATE[st.state] || esc(st.state)) + '</span></td>' +
        '<td class="pp-why">' + why + '</td></tr>';
    }).join('');
    var v = d.verdict || '';
    return '<div class="pp-hd">' + esc(d.sample) + ': QC <span class="pl ' + esc(v.toLowerCase()) + '">' +
      esc(v) + '</span></div><table class="pp-tbl">' + rows + '</table>' +
      '<div class="pp-foot">Each step is as good as the worst check in it. The design is not part of QC: ' +
      'see Validation.' + (d.url ? ' <a href="' + esc(d.url) + '" target="_blank">Open the report →</a>' : '') +
      '</div>';
  }

  // Validation: how it compares with the design, each difference with the reads behind it
  var DOUBT = { read_error: 'possible read error', run: 'run length unresolved' };
  function valHtml(d) {
    var v = d.v || {}, st = v.state || '';
    var head = esc(d.sample) + ': <span class="pl ' + (VCLS[st] || 'na') + '">' + esc(v.label) +
      (v.insert ? ' (insert)' : '') + '</span>' + (d.name ? ' <span class="pp-ref">' + esc(d.name) + '</span>' : '');
    var cov = d.cover ? '<div class="pp-cov"><b>' + esc(d.cover.identity) + ' identity / ' +
      esc(d.cover.coverage) + ' coverage</b> · ' + esc(d.cover.bp) + '</div>' : '';
    var body = '';
    var table = d.table || [];
    if (table.length) {
      body = '<table class="pp-tbl pp-diffs"><thead><tr><th>Base</th><th>Change</th><th>Where</th>' +
        '<th>Reads</th></tr></thead><tbody>' + table.map(function (r) {
          return '<tr' + (r.doubt ? ' class="pp-doubt"' : '') + '><td class="mono">' +
            (r.pos != null ? Number(r.pos).toLocaleString('en-AU') : '-') + '</td><td class="mono">' +
            esc(r.change) + '</td><td>' + esc(r.where || '-') +
            (r.doubt ? ' <span class="pp-tag">' + DOUBT[r.doubt] + '</span>' : '') + '</td><td>' +
            esc(r.reads || '-') + '</td></tr>';
        }).join('') + '</tbody></table>';
    } else if ((d.diffs || []).length) {           // a check stored before the table was kept
      body = '<ul class="pp-list">' + d.diffs.map(function (w) { return '<li>' + esc(w) + '</li>'; }).join('') + '</ul>';
    }
    var say;
    if (st === 'DIFFERS') {
      var n = table.length ? table.filter(function (r) { return !r.doubt; }).length
        : (/^1 /.test(v.reason || '') ? 1 : 2);
      var which = table.length && n < table.length ? 'the unmarked ' : (n === 1 ? 'this ' : 'these ');
      say = n === 1 ? 'The reads back ' + which + 'difference, so it is in the clone, not a sequencing error.'
        : 'The reads back ' + which + 'differences, so they are in the clone, not sequencing errors.';
      say += ' Wanted or not is yours to judge.';
    }
    else if (st === 'MATCH') say = v.insert ? 'The plasmid holds the insert, base for base.'
      : 'The plasmid is the design, base for base, over the whole design.';
    else say = v.reason ? v.reason.charAt(0).toUpperCase() + v.reason.slice(1) + '.' : '';
    // the table marks each run length and possible read error itself; the rest (an insert's share) stay
    var shown = (v.notes || []).filter(function (x) { return !(table.length && /run length|read error/.test(x)); });
    var notes = shown.length ? '<div class="pp-notes">' + shown.map(esc).join(' · ') + '</div>' : '';
    if (st === 'MATCH' && (v.notes || []).length)
      say += ' Noted, not counted: a change the reads don’t back, or a long run’s length they don’t settle.';
    return '<div class="pp-hd">' + head + '</div>' + cov + body + notes +
      '<div class="pp-foot">' + esc(say) + (d.url ? ' <a href="' + esc(d.url) + '" target="_blank">Open the report →</a>' : '') + '</div>';
  }

  var box = null, anchor = null, pinned = false, hideT = null;
  function ensure() {
    if (box) return box;
    box = document.createElement('div');
    box.className = 'pvpop'; box.setAttribute('role', 'dialog'); box.hidden = true;
    box.addEventListener('mouseenter', function () { clearTimeout(hideT); });
    box.addEventListener('mouseleave', function () { if (!pinned) later(); });
    document.body.appendChild(box);
    return box;
  }
  function place(el) {
    // below the trigger, or above it when it fits there and not below; in page coordinates, so a
    // tall one scrolls into view with the page
    var r = el.getBoundingClientRect(), b = box.getBoundingClientRect(), m = 8;
    var top = r.bottom + 6, left = r.left;
    if (top + b.height > window.innerHeight - m && r.top - b.height - 6 > m) top = r.top - b.height - 6;
    left = Math.max(m, Math.min(left, document.documentElement.clientWidth - b.width - m));
    box.style.top = (top + window.scrollY) + 'px'; box.style.left = (left + window.scrollX) + 'px';
  }
  function show(el, pin) {
    var d;
    try { d = JSON.parse(el.getAttribute('data-pop')); } catch (e) { return; }
    clearTimeout(hideT); ensure();
    if (anchor && anchor !== el) anchor.setAttribute('aria-expanded', 'false');
    anchor = el; pinned = !!pin;
    box.innerHTML = d.k === 'qc' ? qcHtml(d) : valHtml(d);
    box.setAttribute('aria-label', el.getAttribute('aria-label') || '');
    box.hidden = false; el.setAttribute('aria-expanded', 'true');
    place(el);
  }
  function hide() {
    clearTimeout(hideT);
    if (box) box.hidden = true;
    if (anchor) anchor.setAttribute('aria-expanded', 'false');
    anchor = null; pinned = false;
  }
  function later() { clearTimeout(hideT); hideT = setTimeout(hide, 180); }
  function trig(t) { return t && t.closest ? t.closest('[data-pop]') : null; }

  document.addEventListener('mouseover', function (e) {
    var el = trig(e.target);
    if (el && !pinned && el !== anchor) show(el, false);
    else if (el) clearTimeout(hideT);
  });
  document.addEventListener('mouseout', function (e) {
    var el = trig(e.target);
    if (el && el === anchor && !pinned && !(e.relatedTarget && el.contains(e.relatedTarget))) later();
  });
  document.addEventListener('click', function (e) {
    var el = trig(e.target);
    if (el) {
      e.preventDefault();
      if (anchor === el && pinned) hide(); else show(el, true);
      return;
    }
    if (box && !box.hidden && !box.contains(e.target)) hide();
  });
  document.addEventListener('focusin', function (e) {
    var el = trig(e.target);
    if (el && el !== anchor) show(el, false);
  });
  document.addEventListener('focusout', function (e) {
    var el = trig(e.target);
    if (el && el === anchor && !pinned && !(box && box.contains(e.relatedTarget))) later();
  });
  document.addEventListener('keydown', function (e) {
    if (e.key === 'Escape' && box && !box.hidden) {
      var a = anchor; hide(); if (a) a.focus();
    }
  });
  // the page scrolling carries it along; a scrolling table box moves the trigger, so follow it
  window.addEventListener('scroll', function (e) {
    if (anchor && box && !box.hidden && e.target !== document) place(anchor);
  }, true);
  window.addEventListener('resize', function () { if (anchor) place(anchor); });

  // the data for one sample's popovers, from a console row (console.js and the share page)
  window.pvPop = {
    qc: function (sample, verdict, steps, url) {
      return JSON.stringify({ k: 'qc', sample: sample, verdict: verdict, steps: steps, url: url || '' });
    },
    val: function (sample, v, rr, url) {
      rr = rr || {};
      return JSON.stringify({ k: 'val', sample: sample, v: v, name: rr.name || '', cover: rr.cover || null,
        table: rr.diff_table || [], diffs: rr.diff_table ? [] : (rr.differences || []), url: url || '' });
    }
  };
})();
