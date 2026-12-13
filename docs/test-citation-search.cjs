// T-GUARDRAIL: a key cited only in the paper must still lead to its bibliography entry.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');

const build = path.join(__dirname, 'build');
const index = vm.runInNewContext(
    fs.readFileSync(path.join(build, 'search_index.js'), 'utf8') + '\ndocumenterSearchIndex'
);
const matches = index.docs.filter(record => record.title === '[winzer2018a]');
assert.equal(matches.length, 1);
const [page, anchor] = matches[0].location.split('#');
assert.equal(anchor, 'bibkey_winzer2018a');
assert.ok(fs.readFileSync(path.join(build, page), 'utf8').includes(`id="${anchor}"`));
