// Run with node --test opencravat_module/wgcma/test/axis.test.cjs
const { test } = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const vm = require('node:vm');
const path = require('node:path');

function widget(counts, implementation, parents = {}, options = {}) {
  // Expose the closure only inside this VM; exercise the production renderer.
  const web = fs.readFileSync(path.join(__dirname, '../../../web/locus_browser.html'), 'utf8');
  const source = (implementation === 'web'
    ? web.slice(web.indexOf('function createCmaLocusWidget'), web.indexOf('const mount =')) + '\nwindow.createWidget = createCmaLocusWidget;'
    : fs.readFileSync(path.join(__dirname, '../wgcma.js'), 'utf8'))
    .replace('  select(state.selected);', '  window.inspect = { state, nodes, ciMax, ciCell, render };\n  select(state.selected);')
    .replace('    select(\'LUAD\');', '    window.inspect = { state, nodes, ciMax, ciCell, render };\n    select(\'LUAD\');')
    .replace('  function extractDirectCounts', '  window.createWidget = createCmaLocusWidget;\n  function extractDirectCounts');
  const elements = new Map();
  const element = selector => {
    if (!elements.has(selector)) elements.set(selector, {
      innerHTML: '', textContent: '', style: { setProperty() {} },
      querySelector: element, listeners: {},
      addEventListener(type, listener) { this.listeners[type] = listener; }, setAttribute() {}
    });
    return elements.get(selector);
  };
  const context = { window: {} };
  vm.runInNewContext(source, context);
  context.window.createWidget(element('container'), {
    baseNodes: Object.keys(counts).map(c => ({ c, n: c, p: parents[c] || 'TISSUE', l: parents[c] ? 2 : 1 })),
    directCounts: counts,
    ...options
  });
  return { ...context.window.inspect, elements };
}

test('web: shared links restore the toggle and carry it to the next variant', () => {
  const web = fs.readFileSync(path.join(__dirname, '../../../web/locus_browser.html'), 'utf8');
  const source = web.slice(web.indexOf('const URL_PARAMS ='), web.indexOf('function applyUrlVariant'));
  for (const search of ['?variant=1', '?variant=0', '?data=0', '']) {
    let url;
    const context = {
      URLSearchParams,
      location: { search, hash: '', pathname: '/locus_browser.html' },
      history: { replaceState(_state, _title, value) { url = value; } },
      document: { getElementById: id => ({ value: id === 'variant-select' ? 'KRAS_G12C' : '' }) }
    };
    vm.runInNewContext(source + '\nthis.restored = WIDGET_STATE;', context);
    const expected = search === '?variant=1';
    let saved;
    const counts = { CARRIER: [1, 100], ZERO: [0, 100], UNTESTED: [0, 0] };
    const w = widget(counts, 'web', {}, {
      initialState: context.restored, onState: s => { saved = s; }
    });
    assert.equal(w.state.onlyVariant, expected);
    assert.equal(/class="chk-variant" checked/.test(w.elements.get('container').innerHTML), expected);
    assert.doesNotMatch(w.elements.get('.rows-el').innerHTML, /data-code="UNTESTED"/);
    w.elements.get('.chk-variant').listeners.change({ target: { checked: true } });
    context.saved = saved;
    vm.runInNewContext('WIDGET_STATE = saved; syncUrl();', context);
    assert.equal(url, '/locus_browser.html?variant=1');
    const next = widget(counts, 'web', {}, { initialState: saved });
    assert.equal(next.state.onlyVariant, true);
    assert.doesNotMatch(next.elements.get('.rows-el').innerHTML, /data-code="ZERO"/);
    w.elements.get('.chk-variant').listeners.change({ target: { checked: false } });
    context.saved = saved;
    vm.runInNewContext('WIDGET_STATE = saved; syncUrl();', context);
    assert.equal(url, '/locus_browser.html');
  }
});

for (const implementation of ['opencravat', 'web']) {
  const makeWidget = (counts, parents) => widget(counts, implementation, parents);

  test(implementation + ': variant toggle filters rolled-up counts in both layouts and search', () => {
    const w = makeWidget({ PARENT: [0, 0], CARRIER: [1, 10], ZERO: [0, 100], UNTESTED: [0, 0] },
      { CARRIER: 'PARENT', ZERO: 'PARENT', UNTESTED: 'PARENT' });
    const rows = () => w.elements.get('.rows-el').innerHTML;
    const toggle = checked => w.elements.get('.chk-variant').listeners.change({ target: { checked } });
    w.state.open.add('PARENT');
    for (const mode of ['tree', 'flat']) {
      w.state.mode = mode;
      w.state.q = '';
      toggle(false);
      assert.match(rows(), /data-code="ZERO"/);
      assert.doesNotMatch(rows(), /data-code="UNTESTED"/);
      toggle(true);
      assert.match(rows(), /data-code="PARENT"/);
      assert.match(rows(), /data-code="CARRIER"/);
      assert.doesNotMatch(rows(), /data-code="ZERO"|data-code="UNTESTED"/);
      w.state.q = 'zero';
      w.render();
      assert.match(rows(), /No matching OncoTree/);
      toggle(false);
      assert.match(rows(), /data-code="ZERO"/);
    }
  });

  test(implementation + ': low-count outliers do not set the domain; clipping is explicit and contained', () => {
    const w = makeWidget({ GOOD: [5, 1000], ZERO: [0, 1], ONE: [1, 1] });
    const { max, fallback } = w.ciMax(w.nodes);
    assert.equal(fallback, false);
    assert.ok(max > 0.011 && max < 0.012);
    const zero = w.ciCell(w.nodes[1], max);
    assert.match(zero, /foverflow right/);
    assert.match(zero, /fzero/);
    assert.match(zero, /79.35/);
    const one = w.ciCell(w.nodes[2], max);
    assert.match(one, /foffscale right/);
    assert.doesNotMatch(one, /class="fcap"/);
    assert.match(one, /left:100%;width:0%/);
    w.state.minN = 0;
    assert.equal(w.ciMax(w.nodes).max, 1);
  });

  test(implementation + ': fallback is announced; no coverage has a finite domain and no interval', () => {
    const w = makeWidget({ LOW: [0, 1] });
    assert.equal(w.ciMax(w.nodes).fallback, true);
    if (implementation === 'web') assert.match(w.elements.get('.axis-note').textContent, /No cancer types meet/);
    else assert.match(w.elements.get('.minN-label').textContent, /none meet it/);
    assert.ok(w.ciMax(w.nodes).max > 0.79);
    const empty = makeWidget({ EMPTY: [0, 0] });
    assert.equal(empty.ciMax(empty.nodes).max, 1);
    assert.match(empty.ciCell(empty.nodes[0], 1), /funtested/);
  });

  test(implementation + ': log labels and marks share the effective domain, including off-scale left values', () => {
    const w = makeWidget({ RARE: [1, 100000] });
    w.state.log = true;
    w.render();
    const { max } = w.ciMax(w.nodes);
    assert.equal(max, 0.01);
    assert.match(w.elements.get('.ci-head-axis').innerHTML, /left:100%">1%/);
    assert.match(w.elements.get('.ci-head-axis').innerHTML, /left:50%/);
    const cell = w.ciCell(w.nodes[0], max);
    assert.match(cell, /foverflow left/);
    assert.match(cell, /foffscale left/);
    assert.doesNotMatch(cell, /class="fcap"/);
  });

  test(implementation + ': search, layout, and expansion preserve a common axis; threshold changes recompute it', () => {
    const w = makeWidget({ GOOD: [5, 1000], OTHER: [10, 50], LOW: [0, 1] }, { LOW: 'GOOD' });
    const axis = () => w.elements.get('.ci-head-axis').innerHTML;
    const initial = axis();
    assert.doesNotMatch(w.elements.get('.rows-el').innerHTML, /data-code="LOW"/);
    w.state.open.add('GOOD');
    w.render();
    assert.match(w.elements.get('.rows-el').innerHTML, /data-code="LOW"/);
    assert.equal(axis(), initial);
    w.state.q = 'good';
    w.render();
    assert.equal(axis(), initial);
    w.state.mode = 'flat';
    w.render();
    assert.equal(axis(), initial);
    w.state.minN = 100;
    w.render();
    assert.notEqual(axis(), initial);
  });

}
