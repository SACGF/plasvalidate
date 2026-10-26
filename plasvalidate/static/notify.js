// "Notify me in this browser when it finishes" (C9), offered when the server sends no mail.
//
// pvNotify.offer(el, key) shows the button *el* (and the [data-notify] box around it, hidden
// until then) where the browser can show notifications;
// pressing it asks permission and remembers *key* (a run) in this browser. pvNotify.done(key,
// title, body) shows the notification once, if *key* was asked for, and forgets it. The pages
// call done() when their poll sees the run's last sample finish, so the page must stay open
// (in a background tab is fine).
(function () {
  var PREFIX = 'pvNotify:';
  function can() { return 'Notification' in window && Notification.permission !== 'denied'; }
  function asked(key) { try { return localStorage.getItem(PREFIX + key) === '1'; } catch (e) { return false; } }
  function remember(key, on) {
    try { if (on) localStorage.setItem(PREFIX + key, '1'); else localStorage.removeItem(PREFIX + key); } catch (e) {}
  }
  window.pvNotify = {
    offer: function (el, key) {
      if (!el || !can()) return;
      var label = function () {
        el.textContent = asked(key) ? 'This browser will tell you when it finishes' : 'Notify me in this browser when it finishes';
        el.disabled = asked(key);
      };
      var box = el.closest('[data-notify]');
      if (box) box.style.display = '';
      label();
      el.addEventListener('click', function () {
        Notification.requestPermission().then(function (p) {
          if (p === 'granted') remember(key, true);
          label();
        });
      });
    },
    done: function (key, title, body) {
      if (!asked(key) || !('Notification' in window) || Notification.permission !== 'granted') return;
      remember(key, false);
      try { new Notification(title, { body: body }); } catch (e) {}
    }
  };
})();
