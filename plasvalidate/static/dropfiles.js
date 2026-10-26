// Drag and drop for the upload boxes (Register a run, and the no-login upload on /demo).
//
// pvDropZone(el, onFiles): dropping a folder or files on *el* calls onFiles(files) with every
// file inside, each carrying pvPath, its path within what was dropped ("fastq_pass/barcode01/
// x.fastq.gz"), which the folder picker gives as webkitRelativePath. Barcodes are found from
// that path the same way either way. A drop that misses the box is swallowed, so the browser
// doesn't open the file and leave the page.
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

  // a drop anywhere else on the page does nothing, rather than navigating to the file
  ['dragover', 'drop'].forEach(function (ev) {
    window.addEventListener(ev, function (e) { e.preventDefault(); });
  });
})();
