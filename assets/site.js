(() => {
  'use strict';
  const example = document.querySelector('.example');
  if (example) {
    const select = document.getElementById('prime');
    const update = () => {
      const prime = select.value;
      example.querySelectorAll('[data-p]').forEach(row => { row.hidden = row.dataset.p !== prime; });
      example.querySelector('#count').lastChild.textContent = prime === '7' ? ' = 2' : ' = 4';
    };
    select.addEventListener('change', update);
    update();
  }
  const lang = document.querySelector('#lang');
  if (lang) {
    const file = lang.getAttribute('href');
    function syncHash() { lang.setAttribute('href', file + location.hash); }
    addEventListener('hashchange', syncHash);
    syncHash();
  }
})();
