const assert = require('node:assert/strict');
const fs = require('node:fs');
const vm = require('node:vm');

const viewer = fs.readFileSync('viewer.htm', 'utf8');
const parserStart = viewer.indexOf('const atomEnergyToKJ =');
const parserEnd = viewer.indexOf('finish_cavity_lines();', parserStart);
assert.ok(parserStart >= 0 && parserEnd > parserStart);
const parseDockContacts = (headers, energies) => {
    const lines = ['Pose: 1', 'Node: 0', ...headers, 'Atom-level interactions:',
        ...energies.map((energy, i) => `Ser${i+1}:OG~(ligand):O1: ${energy} hbond`), ''];
    const state = {fileData: lines.join('\n'), lines, lln: lines.length, lpose: -1, lnode: -1,
        reading_benerg: false, reading_atomlvl: false, visinter: [], $: () => ({show() {}}),
        resapos: {1: {0: {1: {OG: [1,0,0]}, 2: {OG: [2,0,0]}, 3: {OG: [3,0,0]}}}},
        ligapos: {1: {0: {O1: [0,0,0]}}}};
    vm.runInNewContext(viewer.slice(parserStart, parserEnd), state);
    return Array.from(state.visinter[1][0], row => row[2]);
};
const kj = [-1.046, -2.092, -.209];
const visible = kj.slice(0, 2);
assert.deepEqual(parseDockContacts(['# Atom-level energy units: kJ/mol'], kj), visible);
assert.deepEqual(parseDockContacts(['# Atom-level energy units: kcal/mol'], [-.25, -.5, -.05]), visible);
assert.deepEqual(parseDockContacts(['BENERG:', '# (kcal/mol)', ''], kj), visible);

const elements = Object.fromEntries(['gobtn','result','brot','rflp','smiles'].map(id => [id, {
    value: '', disabled: false, classList: {add() {}, remove() {}}
}]));
let cleared = 0;
const context = {
    document: {getElementById: id => elements[id]},
    window: {location: {pathname: '/smiles_view.php'}},
    URLSearchParams, AbortController, Blob, setTimeout, clearTimeout,
    stage: {removeAllComponents() { cleared++; }, setSpin() {},
        loadFile: async () => ({addRepresentation() {}, autoView() {}})},
    color_scheme: 'test',
    fetch: async () => ({ok: false, status: 500, text: async () => ''})
};
vm.createContext(context);
vm.runInContext(fs.readFileSync('www/js/smiles_view.js', 'utf8'), context);
(async () => {
    await context.go('CCO');
    assert.match(elements.result.value, /HTTP 500/);
    assert.equal(elements.gobtn.disabled, false);
    assert.ok(cleared >= 2);
    context.fetch = async () => ({ok: true, status: 200,
        text: async () => JSON.stringify({sdf: 'example\nM  END\n', log: 'fresh molecule'})});
    await context.go('CCO');
    assert.equal(elements.result.value, 'fresh molecule');
    context.stage.loadFile = async () => { throw new Error('Invalid structure'); };
    await context.go('CCO');
    assert.equal(elements.gobtn.disabled, false);
    assert.match(elements.result.value, /Invalid structure/);
    context.fetch = async () => { throw Object.assign(new Error('aborted'), {name: 'AbortError'}); };
    await context.go('CCO');
    assert.match(elements.result.value, /timed out/);
    assert.equal(elements.gobtn.disabled, false);
    console.log('Viewer success, HTTP failure, and display failure passed.');
})().catch(error => { console.error(error); process.exitCode = 1; });
