// Drag and drop for the upload boxes (Register a run, and the no-login upload on /demo), and
// for the sample sheet and reference boxes (pvDropInput).
//
// pvDropZone(el, onFiles): dropping a folder or files on *el* calls onFiles(files) with every
// file inside, each carrying pvPath, its path within what was dropped ("fastq_pass/barcode01/
// x.fastq.gz"), which the folder picker gives as webkitRelativePath. Barcodes are found from
// that path the same way either way. A drop that misses the box is swallowed, so the browser
// doesn't open the file and leave the page.
//
// pvDropInput(input, box): dropping files on *box* (by default the input's label, or its form)
// fills the file *input* as choosing them does: its files are set and input and change fired,
// so the page's own handlers run (the sample sheet's barcode check on Register a run). Only the
// types its accept attribute names are taken, and one file unless it is multiple; a drop that
// can't go there is refused with a short message under it.
//
// pvSendFile(url, makeForm, name, onRetry, signal): POST one file, retrying a dropped
// connection. The portal's own refusals (a bad FASTQ, over the storage limit) carry a JSON
// message and fail at once; a failure with no message (the network, or the web server in front
// of the portal rejecting the request) is retried five times, after about 2, 5, 15, 30 and 60 s.
// The wait is shared: when the connection drops, every file being sent waits it out together
// rather than each spending its own retries. The server removes a partial file and a resent
// file replaces it, so a retry is safe. Resolves with the JSON reply. When the retries run out
// the error carries paused (the page keeps the upload and offers Resume); when *signal* aborts,
// aborted.
(function () {
  function readAll(reader) {
    // readEntries hands back at most ~100 entries per call: keep asking until it's empty
    return new Promise(function (resolve, reject) {
      var out = [];
      (function more() {
        reader.readEntries(function (batch) {
          if (!batch.length) return resolve(out);
          out = out.concat(Array.prototype.slice.call(batch));
          more();
        }, reject);
      })();
    });
  }

  function walk(entry) {
    if (entry.isFile) {
      return new Promise(function (resolve, reject) {
        entry.file(function (f) {
          f.pvPath = (entry.fullPath || f.name).replace(/^\/+/, '');
          resolve([f]);
        }, reject);
      });
    }
    if (entry.isDirectory) {
      return readAll(entry.createReader()).then(function (kids) {
        return Promise.all(kids.map(walk)).then(function (lists) {
          return [].concat.apply([], lists);
        });
      });
    }
    return Promise.resolve([]);
  }

  function filesFrom(dt) {
    var items = dt.items ? Array.prototype.slice.call(dt.items) : [];
    var entries = items.map(function (it) {
      return it.kind === 'file' && it.webkitGetAsEntry ? it.webkitGetAsEntry() : null;
    }).filter(Boolean);
    if (entries.length) {
      return Promise.all(entries.map(walk)).then(function (lists) {
        return [].concat.apply([], lists);
      });
    }
    // no entry API: plain files only (a dropped folder can't be read this way)
    return Promise.resolve(Array.prototype.slice.call(dt.files || []));
  }

  var RETRY_WAITS = [2000, 5000, 15000, 30000, 60000];
  var RETRY_STATUS = { 0: 1, 408: 1, 429: 1, 500: 1, 502: 1, 503: 1, 504: 1 };
  var holdUntil = 0;      // no file is sent before this: the shared wait after a drop

  function stopped() { var e = new Error('upload stopped'); e.aborted = true; return e; }
  function sleep(ms, signal) {
    return new Promise(function (res, rej) {
      if (signal && signal.aborted) return rej(stopped());
      if (ms <= 0) return res();
      var t = setTimeout(res, ms);
      if (signal) signal.addEventListener('abort', function () { clearTimeout(t); rej(stopped()); });
    });
  }

  window.pvSendFile = function (url, makeForm, name, onRetry, signal) {
    function attempt(n) {
      return sleep(holdUntil - Date.now(), signal).then(function () {
        return fetch(url, { method: 'POST', body: makeForm(), signal: signal });
      }).then(function (r) {
        if (r.ok) return r.json();
        return r.text().then(function (t) {
          var j = null;
          try { j = JSON.parse(t); } catch (e) { j = null; }
          var msg = j && (j.detail || j.error);
          // a refusal from the portal explains itself and won't change on a resend
          if (msg && !RETRY_STATUS[r.status]) throw { final: true, message: msg };
          throw { final: false, message: msg || ('HTTP ' + r.status) };
        });
      }, function (e) {
        if (e && e.aborted) throw e;
        if (signal && signal.aborted) throw stopped();
        throw { final: false, message: 'network error' };
      }).catch(function (e) {
        if (e.aborted || (signal && signal.aborted)) throw (e.aborted ? e : stopped());
        if (e.final) throw new Error(e.message);
        if (n >= RETRY_WAITS.length) {
          var err = new Error(name + ': the connection dropped while uploading it (tried ' +
            (n + 1) + ' times over about 2 minutes; ' + e.message + '). If the folder is still ' +
            'syncing (for example from OneDrive) or being written by MinKNOW, wait until it has ' +
            'finished, then resume.');
          err.paused = true;
          throw err;
        }
        if (onRetry) onRetry(name, n + 1);
        // a little jitter, so files cut off together don't all come back at the same instant
        var wait = RETRY_WAITS[n] * (0.8 + 0.4 * Math.random());
        holdUntil = Math.max(holdUntil, Date.now() + wait);
        return attempt(n + 1);
      });
    }
    return attempt(0);
  };

  window.pvDropZone = function (el, onFiles) {
    if (!el) return;
    ['dragenter', 'dragover'].forEach(function (ev) {
      el.addEventListener(ev, function (e) {
        e.preventDefault(); e.stopPropagation();
        e.dataTransfer.dropEffect = 'copy';
        el.classList.add('dragover');
        // a box inside another (the sample sheet's, inside the no-login upload's) takes the
        // drop, so only it is lit
        var outer = el.parentNode && el.parentNode.closest && el.parentNode.closest('.dragover');
        if (outer) outer.classList.remove('dragover');
      });
    });
    el.addEventListener('dragleave', function (e) {
      if (!el.contains(e.relatedTarget)) el.classList.remove('dragover');
    });
    el.addEventListener('drop', function (e) {
      e.preventDefault(); e.stopPropagation();
      el.classList.remove('dragover');
      filesFrom(e.dataTransfer).then(onFiles, function () { onFiles([]); });
    });
  };

  function accepted(input) {
    return (input.getAttribute('accept') || '').split(',').map(function (a) {
      return a.trim().toLowerCase();
    }).filter(Boolean);
  }
  // as a file chooser reads accept: an extension, a type, or a family of types (text/*)
  function takes(acc, f) {
    if (!acc.length) return true;
    var name = f.name.toLowerCase(), type = (f.type || '').toLowerCase();
    return acc.some(function (a) {
      if (a.charAt(0) === '.') return name.slice(-a.length) === a;
      if (a.slice(-2) === '/*') return type.indexOf(a.slice(0, -1)) === 0;
      return type === a;
    });
  }
  function listed(xs, word) {
    return xs.length < 2 ? xs.join('') : xs.slice(0, -1).join(', ') + ' ' + word + ' ' + xs[xs.length - 1];
  }

  window.pvDropInput = function (input, box) {
    if (!input) return;
    box = box || input.closest('label') || input.closest('form') || input.parentNode;
    box.classList.add('drop-in');
    var msg = document.createElement('span');
    msg.className = 'drop-msg'; msg.setAttribute('role', 'alert'); msg.style.display = 'none';
    input.parentNode.appendChild(msg);
    function say(text) { msg.textContent = text; msg.style.display = text ? '' : 'none'; }
    input.addEventListener('change', function () { say(''); });
    pvDropZone(box, function (files) {
      var acc = accepted(input), kinds = acc.filter(function (a) { return a.charAt(0) === '.'; });
      var what = 'this box takes ' + (kinds.length ? listed(kinds, 'or') + ' files' : 'other files');
      var good = files.filter(function (f) { return takes(acc, f); });
      var bad = files.filter(function (f) { return !takes(acc, f); }).map(function (f) { return f.name; });
      var some = bad.length > 3 ? bad.slice(0, 3).join(', ') + ' and ' + (bad.length - 3) + ' more'
        : listed(bad, 'and');
      if (!files.length) return say('Nothing in that drop could be read.');
      if (!good.length) return say(some + ' can\'t go here: ' + what + '.');
      if (!input.multiple && good.length > 1) return say('Drop one file here, not ' + good.length + '.');
      var dt = new DataTransfer();
      good.forEach(function (f) { dt.items.add(f); });
      input.files = dt.files;
      input.dispatchEvent(new Event('input', { bubbles: true }));
      input.dispatchEvent(new Event('change', { bubbles: true }));
      if (bad.length) say('Left out ' + some + ': ' + what + '.');
    });
  };

  // a drop anywhere else on the page does nothing, rather than navigating to the file
  ['dragover', 'drop'].forEach(function (ev) {
    window.addEventListener(ev, function (e) { e.preventDefault(); });
  });
})();

// Helpers both upload pages share.
//
// pvBarcodeOf(path), pvIsMacMetadata(path) and pvReadsToSend(files, pathOf) apply the server's
// own rules (app._barcode_of, app._is_mac_metadata, and what _receive_fastq skips): the
// innermost folder named exactly barcodeNN (or unclassified), else a barcodeNN word in the
// file name; only FASTQ and BAM files, and not reads basecalling failed (fastq_fail, bam_fail), couldn't assign
// (unclassified) or macOS "._" twins. pvSheetBarcodes(text) reads the barcode column of a
// sample sheet the way the server does (comma, semicolon or tab; any case or zero-padding).
// pvTransfer(total) gives bytes, MB/s and time left; pvUploadGuard() warns before the page is
// left mid-upload and keeps the screen from sleeping.
(function () {
  var FASTQ = /\.((fastq|fq)(\.gz)?|bam)$/i, FAIL = /(^|\/)(fastq|bam)_fail(\/|$)/i;

  window.pvBarcodeOf = function (path) {
    var parts = path.split('/');
    for (var k = parts.length - 2; k >= 0; k--) {
      if (/^(barcode\d+|unclassified)$/i.test(parts[k])) return parts[k].toLowerCase();
    }
    var m = parts[parts.length - 1].match(/(?:^|[^A-Za-z0-9])(barcode\d+|unclassified)(?![A-Za-z0-9])/i);
    return m ? m[1].toLowerCase() : null;
  };
  window.pvIsMacMetadata = function (path) {
    var parts = path.split('/');
    return parts[parts.length - 1].indexOf('._') === 0 || parts.slice(0, -1).indexOf('__MACOSX') >= 0;
  };
  // barcode1, Barcode01 and BARCODE001 are all barcode01 (samplesheet.barcode_key)
  window.pvBarcodeKey = function (name) {
    var s = String(name || '').trim(), m = s.match(/^barcode0*(\d+)$/i);
    if (!m) return s.toLowerCase();
    var n = parseInt(m[1], 10);
    return 'barcode' + (n < 10 ? '0' : '') + n;
  };
  // {send: files to upload, skipped: {unclassified: n}}; each kept file's barcode (a flat
  // folder is barcode01) is set as f.pvBarcode
  window.pvReadsToSend = function (files, pathOf) {
    var send = [], unclassified = 0;
    files.forEach(function (f) {
      var path = pathOf(f);
      if (!FASTQ.test(f.name) || FAIL.test(path) || pvIsMacMetadata(path)) return;
      var bc = pvBarcodeOf(path);
      if (bc === 'unclassified') { unclassified++; return; }
      f.pvBarcode = bc || 'barcode01';
      send.push(f);
    });
    return { send: send, skipped: { unclassified: unclassified } };
  };
  window.pvFmtBytes = function (n) {
    if (n >= 1e9) return (n / 1e9).toFixed(2) + ' GB';
    if (n >= 1e6) return (n / 1e6).toFixed(1) + ' MB';
    if (n >= 1e3) return (n / 1e3).toFixed(0) + ' KB';
    return n + ' B';
  };
  // the sheet's barcodes, as keys; null when it has no barcode column
  window.pvSheetBarcodes = function (text) {
    text = String(text || '').replace(/^﻿/, '');
    var lines = text.split(/\r\n|\r|\n/).filter(function (l) { return l.trim(); });
    if (!lines.length) return null;
    var header = lines[0], best = ',', most = 0;
    [',', ';', '\t'].forEach(function (d) {
      var n = header.split(d).length - 1;
      if (n > most) { most = n; best = d; }
    });
    function cells(line) {
      return line.split(best).map(function (c) { return c.trim().replace(/^"(.*)"$/, '$1').trim(); });
    }
    var col = cells(header).map(function (c) { return c.toLowerCase(); }).indexOf('barcode');
    if (col < 0) return null;
    var out = {};
    lines.slice(1).forEach(function (l) {
      var bc = cells(l)[col];
      if (bc) out[pvBarcodeKey(bc)] = 1;
    });
    return out;
  };
  window.pvTransfer = function (total) {
    var start = Date.now(), done = 0;
    function dur(s) {
      if (s < 90) return 'under 2 min';
      if (s < 3600) return 'about ' + Math.round(s / 60) + ' min';
      return 'about ' + (s / 3600).toFixed(1) + ' h';
    }
    return {
      add: function (n) { done += n; },
      text: function () {
        var secs = (Date.now() - start) / 1000, rate = secs > 0 ? done / secs : 0;
        var out = pvFmtBytes(done) + ' of ' + pvFmtBytes(total);
        if (secs >= 5 && rate > 0) {
          out += ' · ' + (rate / 1e6).toFixed(1) + ' MB/s · ' + dur((total - done) / rate) + ' left';
        }
        return out;
      }
    };
  };
  window.pvUploadGuard = function () {
    var on = false, lock = null;
    function warn(e) { if (on) { e.preventDefault(); e.returnValue = ''; } }
    function wake() {
      if (!on || !navigator.wakeLock || document.hidden) return;
      navigator.wakeLock.request('screen').then(function (l) { lock = l; }).catch(function () {});
    }
    window.addEventListener('beforeunload', warn);
    // a wake lock ends when the tab is hidden: take it again when it is shown
    document.addEventListener('visibilitychange', wake);
    return {
      start: function () { on = true; wake(); },
      stop: function () {
        on = false;
        if (lock) { lock.release().catch(function () {}); lock = null; }
      }
    };
  };
})();
