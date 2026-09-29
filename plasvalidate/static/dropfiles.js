// Drag and drop for the upload boxes (Register a run, and the no-login upload on /demo).
//
// pvDropZone(el, onFiles): dropping a folder or files on *el* calls onFiles(files) with every
// file inside, each carrying pvPath, its path within what was dropped ("fastq_pass/barcode01/
// x.fastq.gz"), which the folder picker gives as webkitRelativePath. Barcodes are found from
// that path the same way either way. A drop that misses the box is swallowed, so the browser
// doesn't open the file and leave the page.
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
