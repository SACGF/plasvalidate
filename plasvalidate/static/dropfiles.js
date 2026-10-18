// Drag and drop for the upload boxes (Register a run, and the no-login upload on /demo).
//
// pvDropZone(el, onFiles): dropping a folder or files on *el* calls onFiles(files) with every
// file inside, each carrying pvPath, its path within what was dropped ("fastq_pass/barcode01/
// x.fastq.gz"), which the folder picker gives as webkitRelativePath. Barcodes are found from
// that path the same way either way. A drop that misses the box is swallowed, so the browser
// doesn't open the file and leave the page.
//
// pvSendFile(url, makeForm, name, onRetry): POST one file, retrying a dropped connection. The
// portal's own refusals (a bad FASTQ, over the storage limit) carry a JSON message and fail at
// once; a failure with no message (the network, or the web server in front of the portal
// rejecting the request) is retried twice, after 2 s and 5 s. The server removes a partial file
// and a resent file replaces it, so a retry is safe. Resolves with the JSON reply.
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

  var RETRY_WAITS = [2000, 5000];
  var RETRY_STATUS = { 0: 1, 408: 1, 429: 1, 500: 1, 502: 1, 503: 1, 504: 1 };

  window.pvSendFile = function (url, makeForm, name, onRetry) {
    function attempt(n) {
      return fetch(url, { method: 'POST', body: makeForm() }).then(function (r) {
        if (r.ok) return r.json();
        return r.text().then(function (t) {
          var j = null;
          try { j = JSON.parse(t); } catch (e) { j = null; }
          var msg = j && (j.detail || j.error);
          // a refusal from the portal explains itself and won't change on a resend
          if (msg && !RETRY_STATUS[r.status]) throw { final: true, message: msg };
          throw { final: false, message: msg || ('HTTP ' + r.status) };
        });
      }, function () {
        throw { final: false, message: 'network error' };
      }).catch(function (e) {
        if (e.final || n >= RETRY_WAITS.length) {
          if (e.final) throw new Error(e.message);
          throw new Error(name + ': the connection dropped while uploading it (tried ' + (n + 1) +
            ' times; ' + e.message + '). If the folder is still syncing (for example from OneDrive) ' +
            'or being written by MinKNOW, wait until it has finished and upload again.');
        }
        if (onRetry) onRetry(name, n + 1);
        return new Promise(function (res) { setTimeout(res, RETRY_WAITS[n]); })
          .then(function () { return attempt(n + 1); });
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
