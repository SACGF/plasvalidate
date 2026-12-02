/* PlasValidate 1.3.5: the QC ring's and the Validation pill's popovers on the run pages.
   Any element with data-pop (JSON) opens one: on a mouse's hover, on keyboard focus, and on a
   tap or click, which keeps it open (for phones, and to reach its link). Escape, or a tap or
   click outside, closes it. Delegated from the document, so cells the console poll (or the
   share page) redraws work without wiring: each trigger carries a stable data-pop-key, and an
   open popover follows its trigger to the redrawn one, or closes if it went. The same file
   serves the owner's run page, the dashboard and the share page. */
(function () {
  'use strict';
  function esc(s) {
    return String(s == null ? '' : s).replace(/&/g, '&amp;').replace(/</g, '&lt;')
      .replace(/>/g, '&gt;').replace(/"/g, '&quot;');
  }
  var STATE = { pass: 'PASS', warn: 'WARN', fail: 'FAIL' };
  var VCLS = { MATCH: 'pass', DIFFERS: 'info', PARTIAL: 'warn', NO_MATCH: 'fail', NOT_COMPARED: 'na' };
  function link(url) {
    return url ? ' <a href="' + esc(url) + '" target="_blank">Open the report →</a>' : '';
  }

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
      'see Validation.' + link(d.url) + '</div>';
  }

  // Validation: how it compares with the design, each difference with the reads behind it
  var DOUBT = { read_error: 'possible read error', run: 'run length unresolved' };
  var DOUBTFUL = /run length|read error/;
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
      // the run summary keeps the most serious 12
      if (d.total && d.total > table.length)
        body += '<div class="pp-notes">The ' + table.length + ' most serious of ' +
          Number(d.total).toLocaleString('en-AU') + ' shown; every one is in the report.</div>';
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
    var shown = (v.notes || []).filter(function (x) { return !(table.length && DOUBTFUL.test(x)); });
    var notes = shown.length ? '<div class="pp-notes">' + shown.map(esc).join(' · ') + '</div>' : '';
    if (st === 'MATCH' && (v.notes || []).some(function (x) { return DOUBTFUL.test(x); }))
      say += ' Noted, not counted: a change the reads don’t back, or a long run’s length they don’t settle.';
    return '<div class="pp-hd">' + head + '</div>' + cov + body + notes +
      '<div class="pp-foot">' + esc(say) + link(d.url) + '</div>';
  }

  var box = null, key = null, anchor = null, pinned = false, hideT = null, quiet = false, shownFor = '';
  function ensure() {
    if (box) return box;
    box = document.createElement('div');
    box.className = 'pvpop'; box.id = 'pvpop'; box.setAttribute('role', 'dialog');
    box.tabIndex = -1; box.hidden = true;
    box.addEventListener('mouseenter', function () { clearTimeout(hideT); });
    box.addEventListener('mouseleave', function () { if (!pinned) later(); });
    // leaving the box by the keyboard, other than back to its trigger, closes it
    box.addEventListener('focusout', function (e) {
      var to = e.relatedTarget;
      if (to && (box.contains(to) || to === current())) return;
      if (!pinned || to) later();
    });
    document.body.appendChild(box);
    return box;
  }
  function keyOf(el) { return el.getAttribute('data-pop-key') || ''; }
  // the open popover's trigger: the same element, or the one the poll redrew in its place
  function current() {
    if (anchor && anchor.isConnected) return anchor;
    if (!key) return null;
    var found = null;
    [].some.call(document.querySelectorAll('[data-pop-key]'), function (el) {
      if (keyOf(el) === key) { found = el; return true; }
      return false;
    });
    if (found) {
      anchor = found;
      found.setAttribute('aria-expanded', 'true'); found.setAttribute('aria-controls', 'pvpop');
      // the poll can bring new data (a re-run finished): show it
      if (found.getAttribute('data-pop') !== shownFor) render(found);
    }
    return found;
  }
  function same(el) { return !!el && (el === anchor || (!!key && keyOf(el) === key)); }
  function bottomLimit() {
    // above the cookie notice while it shows
    var c = document.getElementById('cookie-consent'), lim = window.innerHeight;
    if (c && c.offsetParent !== null && getComputedStyle(c).display !== 'none') {
      var r = c.getBoundingClientRect();
      if (r.height) lim = Math.min(lim, r.top);
    }
    return lim;
  }
  function place() {
    var el = current();
    if (!el) { hide(); return; }
    // below the trigger, or above it when it fits there and not below; in page coordinates,
    // so a tall one scrolls into view with the page
    var r = el.getBoundingClientRect(), b = box.getBoundingClientRect(), m = 8;
    var top = r.bottom + 6, left = r.left, lim = bottomLimit();
    if (top + b.height > lim - m && r.top - b.height - 6 > m) top = r.top - b.height - 6;
    left = Math.max(m, Math.min(left, document.documentElement.clientWidth - b.width - m));
    box.style.top = (top + window.scrollY) + 'px'; box.style.left = (left + window.scrollX) + 'px';
  }
  function render(el) {
    var d;
    try { d = JSON.parse(el.getAttribute('data-pop')); } catch (e) { return false; }
    shownFor = el.getAttribute('data-pop');
    box.innerHTML = d.k === 'qc' ? qcHtml(d) : valHtml(d);
    box.setAttribute('aria-label', el.getAttribute('aria-label') || '');
    return true;
  }
  function show(el, pin) {
    clearTimeout(hideT); ensure();
    if (anchor && !same(el) && anchor.isConnected) anchor.setAttribute('aria-expanded', 'false');
    if (!render(el)) return;
    anchor = el; key = keyOf(el) || null; pinned = !!pin;
    box.hidden = false;
    el.setAttribute('aria-expanded', 'true'); el.setAttribute('aria-controls', 'pvpop');
    place();
  }
  function hide() {
    clearTimeout(hideT);
    if (box) box.hidden = true;
    if (anchor && anchor.isConnected) anchor.setAttribute('aria-expanded', 'false');
    anchor = null; key = null; pinned = false; shownFor = '';
  }
  function open() { return !!box && !box.hidden; }
  function later() { clearTimeout(hideT); hideT = setTimeout(hide, 180); }
  function trig(t) { return t && t.closest ? t.closest('[data-pop]') : null; }

  // a real mouse's hover only: a touch's emulated hover would open it before the tap's click,
  // and iOS Safari can then drop the click
  document.addEventListener('pointerover', function (e) {
    if (e.pointerType !== 'mouse') return;
    var el = trig(e.target);
    if (el && !pinned && !same(el)) show(el, false);
    else if (el) clearTimeout(hideT);
  });
  document.addEventListener('pointerout', function (e) {
    if (e.pointerType !== 'mouse') return;
    var el = trig(e.target);
    if (el && same(el) && !pinned && !(e.relatedTarget && (el.contains(e.relatedTarget) ||
        (box && box.contains(e.relatedTarget))))) later();
  });
  document.addEventListener('click', function (e) {
    var el = trig(e.target);
    if (!el) return;
    e.preventDefault();
    if (same(el) && pinned) hide(); else show(el, true);
  });
  // a tap or click outside: pointerdown, as iOS sends no click from a non-clickable area
  document.addEventListener('pointerdown', function (e) {
    if (!open() || box.contains(e.target) || trig(e.target)) return;
    hide();
  }, true);
  document.addEventListener('focusin', function (e) {
    if (quiet) return;                      // focus handed back to the trigger by Escape
    var el = trig(e.target);
    if (el && !same(el)) show(el, false);
  });
  document.addEventListener('focusout', function (e) {
    var el = trig(e.target);
    if (el && same(el) && !pinned && !(box && box.contains(e.relatedTarget))) later();
  });
  document.addEventListener('keydown', function (e) {
    if (!open()) return;
    if (e.key === 'Escape') {
      var a = current(); hide();
      if (a) { quiet = true; a.focus(); setTimeout(function () { quiet = false; }, 0); }
      return;
    }
    // Tab from the trigger goes into the popover (to its report link), as it is not next in
    // the page's order; Shift+Tab from its first stop goes back to the trigger
    if (e.key === 'Tab' && !e.shiftKey && same(document.activeElement)) {
      var first = box.querySelector('a[href]');
      if (first) { e.preventDefault(); clearTimeout(hideT); first.focus(); }
    } else if (e.key === 'Tab' && e.shiftKey && box.contains(document.activeElement)) {
      var t = current();
      if (t) { e.preventDefault(); t.focus(); }
    }
  });
  // the page scrolling carries it along; a scrolling table box moves the trigger, so follow it
  window.addEventListener('scroll', function (e) {
    if (open() && e.target !== document) place();
  }, true);
  window.addEventListener('resize', function () { if (open()) place(); });
  // a poll that redrew the trigger: follow it, or close if it has gone
  setInterval(function () { if (open() && anchor && !anchor.isConnected) place(); }, 500);

  // the data for one sample's popovers, from a console row (console.js and the share page)
  window.pvPop = {
    qc: function (sample, verdict, steps, url) {
      return JSON.stringify({ k: 'qc', sample: sample, verdict: verdict, steps: steps, url: url || '' });
    },
    val: function (sample, v, rr, url) {
      rr = rr || {};
      return JSON.stringify({ k: 'val', sample: sample, v: v, name: rr.name || '', cover: rr.cover || null,
        table: rr.diff_table || [], total: rr.n_differences || 0,
        diffs: rr.diff_table ? [] : (rr.differences || []), url: url || '' });
    }
  };
})();
