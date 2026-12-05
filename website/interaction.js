(() => {
  'use strict';
  const body = document.body;
  const framework = body.classList.contains('framework-page');
  const reduced = matchMedia('(prefers-reduced-motion: reduce)');
  const header = document.querySelector('.header');
  const primary = header?.querySelector('nav');
  if (!header || !primary) return;

  // Native links remain the navigation model; the mobile menu is a disclosure.
  const menu = document.createElement('button');
  menu.className = 'menu-toggle';
  menu.type = 'button';
  menu.textContent = 'Menu';
  primary.id = 'primary-navigation';
  menu.setAttribute('aria-controls', primary.id);
  menu.setAttribute('aria-expanded', 'false');
  header.insertBefore(menu, primary);
  body.classList.add('navigation-ready');
  function closeMenu() {
    menu.setAttribute('aria-expanded', 'false');
    header.classList.remove('menu-open');
  }
  menu.addEventListener('click', () => {
    const open = menu.getAttribute('aria-expanded') !== 'true';
    menu.setAttribute('aria-expanded', String(open));
    header.classList.toggle('menu-open', open);
  });
  primary.addEventListener('click', (event) => {
    if (event.target.closest('a')) closeMenu();
  });
  document.addEventListener('keydown', (event) => {
    if (event.key === 'Escape' && header.classList.contains('menu-open')) {
      closeMenu(); menu.focus();
    }
  });
  document.addEventListener('click', (event) => {
    if (!header.contains(event.target)) closeMenu();
  });
  header.addEventListener('focusout', () => {
    setTimeout(() => { if (!header.contains(document.activeElement)) closeMenu(); }, 0);
  });
  matchMedia('(max-width: 1000px)').addEventListener('change', closeMenu);

  const hero = document.querySelector(framework ? '.framework-hero' : '.hero');
  hero.id ||= 'top';
  const items = [{node: hero, label: framework ? 'Agent framework' : 'Overview'}];
  if (framework) {
    document.querySelectorAll('.framework-contents a').forEach((link) => {
      const node = document.querySelector(link.hash);
      if (node) items.push({node, label: link.textContent.replace(/^\d+\s*\/\s*/, ''), link});
    });
  } else {
    const sections = [
      ['.science', 'The science'], ['.stack', 'The stack'],
      ['.framework-intro', 'The agent'], ['.research', 'Research'],
      ['.interfaces', 'Interfaces'], ['.purpose', 'The purpose'],
      ['.animals', 'The Animal Loop'], ['.videos', 'Videos'], ['.get-started', 'Get started']
    ];
    sections.forEach(([selector, label]) => {
      const node = document.querySelector(selector);
      if (!node || node.hidden) return;
      node.id ||= selector.slice(1);
      items.push({node, label});
    });
  }
  const rail = document.createElement('nav');
  rail.className = 'section-rail';
  rail.setAttribute('aria-label', 'Page sections');
  items.forEach((item) => {
    const link = document.createElement('a');
    link.href = '#' + item.node.id;
    link.setAttribute('aria-label', item.label);
    const label = document.createElement('span'); label.textContent = item.label;
    link.append(label); rail.append(link); item.rail = link;
  });
  body.append(rail);
  const mobile = document.createElement('nav');
  mobile.className = 'mobile-sections';
  mobile.setAttribute('aria-label', 'Page sections');
  const label = document.createElement('label');
  label.htmlFor = 'section-select'; label.textContent = 'On this page';
  const select = document.createElement('select'); select.id = label.htmlFor;
  items.forEach((item) => select.add(new Option(item.label, item.node.id)));
  const top = document.createElement('a'); top.href = '#' + hero.id; top.textContent = 'Top';
  mobile.append(label, select, top); body.append(mobile);
  select.addEventListener('change', () => {
    const node = document.getElementById(select.value);
    if (!node) return;
    location.hash = node.id;
    node.tabIndex = -1; node.focus({preventScroll: true});
  });
  let current = -1;
  let queued = false;
  function updateSection() {
    queued = false;
    const offset = header.getBoundingClientRect().height + 90;
    let next = 0;
    items.forEach((item, index) => {
      if (item.node.getBoundingClientRect().top <= offset) next = index;
    });
    if (innerHeight + scrollY >= document.documentElement.scrollHeight - 3) next = items.length - 1;
    header.classList.toggle('is-scrolled', scrollY > 24);
    if (current === next) return;
    current = next;
    primary.querySelectorAll('a[href^="#"]').forEach((link) => {
      if (link.hash === '#' + items[next].node.id) link.setAttribute('aria-current', 'location');
      else link.removeAttribute('aria-current');
    });
    items.forEach((item, index) => {
      [item.link, item.rail].filter(Boolean).forEach((link) => {
        if (index === next) link.setAttribute('aria-current', 'location');
        else link.removeAttribute('aria-current');
      });
    });
    // Do not change a native picker while someone is operating it.
    if (document.activeElement !== select) select.value = items[next].node.id;
  }
  function schedule() {
    if (!queued) { queued = true; requestAnimationFrame(updateSection); }
  }
  addEventListener('scroll', schedule, {passive: true});
  addEventListener('resize', schedule);
  addEventListener('load', schedule);
  document.addEventListener('toggle', schedule, true);
  select.addEventListener('blur', () => { select.value = items[current].node.id; });
  if ('ResizeObserver' in window) new ResizeObserver(schedule).observe(document.querySelector('main'));
  updateSection();

  // Decorative orbital paths: the labels remain stationary and readable.
  const orbit = document.querySelector('.framework-orbit');
  if (orbit) {
    const ns = 'http://www.w3.org/2000/svg';
    const svg = document.createElementNS(ns, 'svg');
    svg.setAttribute('viewBox', '0 0 300 300');
    svg.setAttribute('aria-hidden', 'true'); svg.classList.add('orbit-paths');
    // An s shell around the core: spherical, so a soft round cloud and one
    // ring, beneath the three elongated orbits.
    const defs = document.createElementNS(ns, 'defs');
    const grad = document.createElementNS(ns, 'radialGradient');
    grad.setAttribute('id', 'orbit-s-cloud');
    [['0%', '#b7e5ff', '0.22'], ['62%', '#91b5d9', '0.10'], ['100%', '#91b5d9', '0']].forEach(([offset, color, opacity]) => {
      const stop = document.createElementNS(ns, 'stop');
      stop.setAttribute('offset', offset); stop.setAttribute('stop-color', color); stop.setAttribute('stop-opacity', opacity);
      grad.append(stop);
    });
    defs.append(grad); svg.append(defs);
    const shell = document.createElementNS(ns, 'g'); shell.classList.add('orbit-s');
    const cloud = document.createElementNS(ns, 'circle');
    for (const [key, value] of Object.entries({cx:150, cy:150, r:86})) cloud.setAttribute(key, value);
    cloud.classList.add('orbit-s-cloud');
    const ring = document.createElementNS(ns, 'circle');
    for (const [key, value] of Object.entries({cx:150, cy:150, r:72})) ring.setAttribute(key, value);
    ring.classList.add('orbit-s-ring');
    shell.append(cloud, ring); svg.append(shell);
    [0, 60, 120].forEach((angle, index) => {
      const group = document.createElementNS(ns, 'g');
      group.style.setProperty('--orbit-angle', angle + 'deg');
      group.style.setProperty('--orbit-duration', (24 + index * 9) + 's');
      const ellipse = document.createElementNS(ns, 'ellipse');
      for (const [key, value] of Object.entries({cx:150,cy:150,rx:124,ry:58})) ellipse.setAttribute(key, value);
      const dot = document.createElementNS(ns, 'circle');
      dot.setAttribute('cx', '274'); dot.setAttribute('cy', '150'); dot.setAttribute('r', '4');
      group.append(ellipse, dot); svg.append(group);
    });
    orbit.prepend(svg);
    // Motion follows the system's reduced-motion setting; there is no
    // separate switch on this page.
    function applyMotion() { body.classList.toggle('motion-paused', reduced.matches); }
    reduced.addEventListener('change', applyMotion);
    applyMotion();
  }
  if ('IntersectionObserver' in window) {
    const observer = new IntersectionObserver((entries) => {
      entries.forEach(({target, isIntersecting}) => target.classList.toggle('motion-visible', isIntersecting));
    }, {rootMargin:'40px'});
    document.querySelectorAll('.framework-orbit, .framework-system').forEach((node) => observer.observe(node));
  }
  document.addEventListener('visibilitychange', () => body.classList.toggle('page-hidden', document.hidden));
})();
