// The New run view: inputs, what to compare with, where to save, and
// options. Checked before a run starts so a bad input fails here, not
// minutes into a run.

const files = { assembly: null, reference: null, proteome: null };
let outdir = null;
let outdirInfo = null;
let outdirChosen = false;       // picked by the user: stop suggesting one
let prefilled = false;          // holds a past run's form ("Run again", "Edit run")

const mode = () => document.querySelector('input[name=mode]:checked').value;
const engine = () => document.querySelector('input[name=engine]:checked').value;

// ---------- files ----------

const FASTA = [{ name: 'FASTA', extensions: ['fa', 'fasta', 'fna', 'faa', 'fas', 'fsa', 'gz'] }, { name: 'All files', extensions: ['*'] }];
const NOT_FASTA = 'This doesn\'t look like a FASTA file (it should start with a ">" line, optionally gzipped).';

function setFile(key, f) {
    files[key] = f;
    const meta = `${fmtBytes(f.bytes)}${f.kind === 'gzip-fasta' ? ' · gzipped FASTA' : f.kind === 'fasta' ? ' · FASTA' : ''}`;
    if (key === 'assembly') {
        $('#drop-assembly').hidden = true;
        const card = $('#card-assembly');
        card.hidden = false;
        card.querySelector('.file-name').textContent = baseName(f.path);
        card.querySelector('.file-name').title = f.path;
        card.querySelector('.file-meta').textContent = meta;
    } else {
        const slot = $(`#slot-${key}`);
        slot.classList.add('filled');
        slot.querySelector('.file-name').textContent = baseName(f.path);
        slot.querySelector('.file-name').title = f.path;
        slot.querySelector('.file-meta').textContent = meta;
        slot.querySelector('button').textContent = 'Change…';
    }
    setStatus(`#status-${key}`, f.kind === 'other' ? 'bad' : null, NOT_FASTA);
    updatePreflight();
    suggestOutdir();
    refreshForm();
}

// a reference/proteome slot's empty text, as index.html has it
const SLOT_EMPTY = Object.fromEntries(['reference', 'proteome'].map((key) => [key, $(`#slot-${key} .file-name`).textContent]));

function clearFile(key) {
    files[key] = null;
    if (key === 'assembly') {
        $('#drop-assembly').hidden = false;
        $('#card-assembly').hidden = true;
    } else {
        const slot = $(`#slot-${key}`);
        slot.classList.remove('filled');
        slot.querySelector('.file-name').textContent = SLOT_EMPTY[key];
        slot.querySelector('.file-name').title = '';
        slot.querySelector('.file-meta').textContent = '';
        slot.querySelector('button').textContent = 'Choose…';
    }
    setStatus(`#status-${key}`, null);
}

document.querySelectorAll('[data-pick]').forEach((btn) => {
    btn.addEventListener('click', async () => {
        const f = await window.qs.pickFile({ title: btn.dataset.title, filters: FASTA }).catch((e) => {
            setStatus(`#status-${btn.dataset.pick}`, 'bad', e.message);
            return null;
        });
        if (f) setFile(btn.dataset.pick, f);
    });
});

// drag and drop onto the genome area or a reference/proteome slot; a file
// dropped anywhere else must not make the window navigate to it
window.addEventListener('dragover', (e) => e.preventDefault());
window.addEventListener('drop', (e) => e.preventDefault());
document.querySelectorAll('[data-drop]').forEach((zone) => {
    const key = zone.dataset.drop;
    zone.addEventListener('dragover', (e) => {
        e.preventDefault();
        zone.classList.add('over');
    });
    zone.addEventListener('dragleave', () => zone.classList.remove('over'));
    zone.addEventListener('drop', async (e) => {
        e.preventDefault();
        zone.classList.remove('over');
        const file = e.dataTransfer.files[0];
        if (!file) return;
        try {
            setFile(key, await window.qs.inspectFile(window.qs.pathForFile(file)));
        } catch (err) {
            setStatus(`#status-${key}`, 'bad', cleanIpcError(err));
        }
    });
});

// ---------- compare with ----------

// My own files can still take the proteome from NCBI. Anything from NCBI
// is searched outwards from your genome's organism, so that's asked for then.
let proteomeFromNcbi = false;
const needsOrganism = () => mode() !== 'manual' || proteomeFromNcbi;

function showMode() {
    const m = mode();
    $('#mode-manual').hidden = m !== 'manual';
    $('#mode-chosen').hidden = m !== 'chosen';
    $('#mode-auto').hidden = m !== 'auto';
    $('#slot-proteome').hidden = proteomeFromNcbi;
    $('#slot-proteome-ncbi').hidden = !proteomeFromNcbi;
    $('#btn-proteome-ncbi').hidden = proteomeFromNcbi;
    $('#organism').hidden = !needsOrganism();
    $('#organism-taxid').hidden = !needsOrganism();
    $('#organism-hint').hidden = m === 'auto';
    // a chosen species fixes the reference itself, so the limit only reaches the proteome
    $('#max-rank-label').textContent = m === 'auto' ? 'Look as far as' : 'Look for a proteome as far as';
    $('#exclude-label').textContent = m === 'auto' ? 'Never pick a same-species reference or proteome' : 'Never pick a same-species proteome';
    updatePreflight();
    suggestOutdir();
    refreshForm();
}
document.querySelectorAll('input[name=mode]').forEach((r) => r.addEventListener('change', showMode));
$('#btn-proteome-ncbi').addEventListener('click', () => { proteomeFromNcbi = true; showMode(); });
$('#btn-proteome-own').addEventListener('click', () => { proteomeFromNcbi = false; showMode(); });

// A species search (your genome's organism, or the reference species):
// name suggestions once typing pauses, and the taxid they fill, checked
// against NCBI as it's typed. Answers for text changed since are dropped.
// NCBI being unreachable doesn't block a run: the pipeline checks it again.
function taxonPicker({ search, results, searchStatus, taxid, taxidStatus }) {
    const p = { state: { status: 'empty' }, pending: Promise.resolve() };
    let suggestTimer = null;
    let checkTimer = null;

    const show = (t) => {
        p.state = t;
        const text = {
            invalid: ['bad', 'Not a taxid: NCBI taxids are positive whole numbers (e.g. 4932).'],
            checking: ['', 'Checking with NCBI…'],
            found: ['ok', `✓ ${t.name}${t.rank ? ` · ${t.rank}` : ''}${t.common ? ` · ${t.common}` : ''}`],
            unknown: ['bad', `NCBI has no taxon ${t.taxid}.`],
            unchecked: ['', 'Couldn\'t reach NCBI to check this taxid; the run will check it.'],
        }[t.status];
        if (text) setStatus(taxidStatus, ...text);
        else setStatus(taxidStatus, null);
        // a bare taxid in the search box (typed, or a past run's without
        // its name) gets the name NCBI gave it
        if (t.status === 'found' && t.name && $(search).value.trim() === String(t.taxid)) $(search).value = t.name;
        if (t.status === 'found') suggestOutdir();
        refreshForm();
    };

    p.check = () => {
        clearTimeout(checkTimer);
        const v = $(taxid).value.trim();
        if (!v) return show({ status: 'empty' });
        if (!/^[1-9]\d*$/.test(v)) return show({ status: 'invalid', taxid: v });
        if (p.state.taxid === v && ['found', 'unknown'].includes(p.state.status)) return;
        show({ status: 'checking', taxid: v });
        p.pending = new Promise((resolve) => {
            checkTimer = setTimeout(async () => {
                let t;
                try {
                    const r = await window.qs.lookupTaxon(v);
                    t = r.found ? { status: 'found', ...r } : { status: 'unknown', taxid: v };
                } catch {
                    t = { status: 'unchecked', taxid: v };
                }
                // typed on since: a newer check owns the status
                if ($(taxid).value.trim() === v) show(t);
                resolve();
            }, 400);
        });
    };

    // a taxid and its name, as a past run had them
    p.set = (id, name) => {
        $(taxid).value = id || '';
        $(search).value = name || id || '';
        p.check();
    };

    $(search).addEventListener('input', () => {
        clearTimeout(suggestTimer);
        const q = $(search).value.trim();
        if (/^\d+$/.test(q)) {
            $(taxid).value = q;
            $(results).hidden = true;
            p.check();
            return;
        }
        if (q.length < 3) { $(results).hidden = true; return; }
        suggestTimer = setTimeout(async () => {
            let hits = [];
            try {
                hits = await window.qs.suggestTaxon(q);
                if ($(search).value.trim() !== q) return;
                setStatus(searchStatus, hits.length ? null : '', `NCBI knows no taxon called "${q}". Check the spelling, or type a taxid.`);
            } catch (e) {
                if ($(search).value.trim() !== q) return;
                setStatus(searchStatus, 'warn', /busy/.test(String(e.message))
                    ? 'NCBI is busy right now: try again in a moment, or type a taxid.'
                    : 'Can\'t reach NCBI to search by name. Check the internet connection, type a taxid instead, or use your own files.');
            }
            $(results).replaceChildren(...hits.slice(0, 12).map((t) => h('li', {
                onclick: () => {
                    $(taxid).value = t.tax_id;
                    $(search).value = t.sci_name;
                    $(results).hidden = true;
                    show({ status: 'found', taxid: t.tax_id, name: t.sci_name, rank: t.rank?.toLowerCase(), common: t.common_name });
                },
            }, `${t.sci_name} `, h('small', { text: [t.rank?.toLowerCase(), t.common_name, `taxid ${t.tax_id}`].filter(Boolean).join(' · ') }))));
            $(results).hidden = hits.length === 0;
        }, 450);
    });
    $(taxid).addEventListener('input', p.check);
    return p;
}

const organism = taxonPicker({ search: '#taxon-search', results: '#taxon-results', searchStatus: '#search-status',
    taxid: '#taxid', taxidStatus: '#taxid-status' });
const referenceTaxon = taxonPicker({ search: '#ref-search', results: '#ref-results', searchStatus: '#ref-search-status',
    taxid: '#ref-taxid', taxidStatus: '#ref-taxid-status' });

// An exact assembly, used instead of the reference species: checked
// against the schema's pattern, then NCBI, as it's typed.
let assembly = { status: 'empty' };
let assemblyCheck = Promise.resolve();
let assemblyTimer = null;

function showAssembly(a) {
    assembly = a;
    const instead = $('#ref-taxid').value.trim() ? ', used instead of the species above' : '';
    const text = {
        invalid: ['bad', 'Not an assembly accession: those look like GCA_000001405.29 or GCF_000001215.4.'],
        checking: ['', 'Checking with NCBI…'],
        found: ['ok', `✓ ${a.organism}${a.level ? ` · ${a.level}` : ''}${instead}`],
        unknown: ['bad', `NCBI has no assembly ${a.accession}.`],
        unchecked: ['', 'Couldn\'t reach NCBI to check this assembly; the run will check it.'],
    }[a.status];
    if (text) setStatus('#ref-accession-status', ...text);
    else setStatus('#ref-accession-status', null);
    suggestOutdir();
    refreshForm();
}

function checkAccession() {
    clearTimeout(assemblyTimer);
    const v = $('#ref-accession').value.trim();
    const pattern = new RegExp(schema.reference_accession?.pattern || '^GC[AF]_[0-9]{9}\\.[0-9]+$');
    if (!v) return showAssembly({ status: 'empty' });
    if (!pattern.test(v)) return showAssembly({ status: 'invalid', accession: v });
    if (assembly.accession === v && ['found', 'unknown'].includes(assembly.status)) return;
    showAssembly({ status: 'checking', accession: v });
    assemblyCheck = new Promise((resolve) => {
        assemblyTimer = setTimeout(async () => {
            let a;
            try {
                const r = await window.qs.lookupAssembly(v);
                a = r.found ? { status: 'found', ...r, accession: v } : { status: 'unknown', accession: v };
            } catch {
                a = { status: 'unchecked', accession: v };
            }
            if ($('#ref-accession').value.trim() === v) showAssembly(a);
            resolve();
        }, 400);
    });
}
$('#ref-accession').addEventListener('input', checkAccession);

// the exact assembly is behind a link, like the NCBI proteome: shown once
// asked for, or when it holds a value
function showAccessionRow(show) {
    $('#ref-accession-row').hidden = !show;
    $('#btn-ref-accession').hidden = show;
}
$('#btn-ref-accession').addEventListener('click', () => {
    showAccessionRow(true);
    $('#ref-accession').focus();
});

// ---------- where to save ----------

// Documents/quick_synteny/<target>_vs_<taxid or reference>, a new one per
// run, unless the user picked a folder. Suggestions are numbered so a late
// one can't replace a newer one, a picked folder, or a cleared form.
let suggestTimerOut = null;
let suggestSeq = 0;
const PATH_EMPTY = $('#path-outdir').textContent;
function suggestOutdir(force = false) {
    if (outdirChosen && !force) return;
    clearTimeout(suggestTimerOut);
    const seq = ++suggestSeq;
    suggestTimerOut = setTimeout(async () => {
        if (!files.assembly) return;
        // named after what it's compared with: the taxid it climbs from,
        // the chosen reference, or the reference file
        const chosen = $('#ref-accession').value.trim() || $('#ref-taxid').value.trim();
        const d = await window.qs.defaultOutdir({
            assembly: files.assembly.path,
            taxid: mode() === 'auto' ? $('#taxid').value.trim() : mode() === 'chosen' ? chosen : '',
            reference: mode() === 'manual' ? files.reference?.path : '',
        });
        if (seq !== suggestSeq) return;
        applyOutdir(d);
    }, 150);
}

// stops any suggestion still on its way (suggestOutdir)
function dropSuggestion() {
    clearTimeout(suggestTimerOut);
    suggestSeq++;
}

$('#pick-outdir').addEventListener('click', async () => {
    const d = await window.qs.pickDir({ title: 'Save the run in…' });
    if (!d) return;
    outdirChosen = true;
    dropSuggestion();
    applyOutdir(d);
});

// what's in the folder decides the note under it; writing into one that
// holds other things (like ~/Downloads) would scatter results, work/ and
// .nextflow/ among them, so a subfolder is offered instead
function applyOutdir(d) {
    outdir = d.path;
    outdirInfo = d;
    $('#path-outdir').textContent = tildify(d.path);
    $('#path-outdir').title = d.path;
    $('#btn-subfolder').hidden = true;
    $('#resume-row').hidden = !d.isRun;
    if (!d.isRun) document.querySelector('[name=resume]').checked = false;
    if (d.isNew) {
        setStatus('#outdir-status', '', 'A new folder, made when the run starts.');
    } else if (d.unreadable) {
        setStatus('#outdir-status', 'bad', 'macOS won\'t let the app read this folder. Choose another, or allow it in '
            + 'System Settings → Privacy & Security → Files and Folders.');
    } else if (!d.writable) {
        setStatus('#outdir-status', 'bad', 'This folder can\'t be written to. Choose another one.');
    } else if (d.isRun) {
        setStatus('#outdir-status', '', 'An earlier run is in this folder.');
    } else if (!d.empty) {
        setStatus('#outdir-status', 'warn', 'This folder isn\'t empty: results, work/ and .nextflow/ would go straight into it.');
        $('#btn-subfolder').hidden = false;
        $('#btn-subfolder').textContent = 'Use a new subfolder instead';
    } else {
        setStatus('#outdir-status', null);
    }
    refreshForm();
}

$('#btn-subfolder').addEventListener('click', async () => {
    const name = await window.qs.suggestRunName({ assembly: files.assembly?.path, taxid: $('#taxid').value.trim() });
    applyOutdir({ path: `${outdirInfo.path.replace(/\/$/, '')}/${name}`, writable: true, empty: true, isRun: false, isNew: true });
});

// ---------- options ----------

function updateEngineHint() {
    const docker = state.docker;
    if (engine() === 'conda') {
        $('#engine-hint').textContent = 'Each tool runs in a conda environment the app builds from the pipeline\'s envs/*.yml: '
            + 'a few minutes and some downloads the first time, reused after that.';
        setStatus('#docker-status', null);
    } else {
        $('#engine-hint').textContent = 'Each tool runs in its pinned container image, the same ones the HPC profile uses.';
        if (docker === 'checking') setStatus('#docker-status', '', 'Checking Docker…');
        else if (docker?.ok) setStatus('#docker-status', 'ok', `✓ Docker ${docker.version}${docker.memBytes ? ` · ${(docker.memBytes / 2 ** 30).toFixed(1)} GB for containers` : ''}`);
        else if (docker) setStatus('#docker-status', 'bad', `${docker.message}: start Docker Desktop, or use Conda.`);
    }
}

async function refreshDocker() {
    state.docker = 'checking';
    updateEngineHint();
    state.docker = await window.qs.checkDocker();
    updateEngineHint();
    updatePreflight();
}
// Docker is checked afresh each time its engine is picked, never otherwise
document.querySelectorAll('input[name=engine]').forEach((r) => {
    r.addEventListener('change', () => {
        if (engine() === 'docker') refreshDocker();
        else updateEngineHint();
        updatePreflight();
    });
});

// what the pipeline requests for a whole-genome run, mirroring
// modules/local/miniprot_align.nf: the index build, indexGbPerGb() per Gb
// plus 1 GB, and the alignment, the index (about indexFileGbPerGb() per Gb
// of genome) times 1 + 0.5 per thread (4 here, as process_high) plus 2 GB.
// By -M; 0 is unmeasured, so twice 1's (README, "Large genomes")
function miniprotM() {
    const v = $('[name=miniprot_m]').value.trim();
    return v === '' ? (schema.miniprot_m?.default ?? 2) : Number(v);
}
function indexGbPerGb() {
    const m = miniprotM();
    return m <= 0 ? 16 : m === 1 ? 8 : 4;
}
// measured index files: ~1.1-1.3 GB per Gb at -M 2 -L 45, ~2.3-2.7 at
// -M 1 -L 30, ~1 at -M 3
function indexFileGbPerGb() {
    const m = miniprotM();
    return m <= 0 ? 5.4 : m === 1 ? 2.7 : m === 2 ? 1.3 : 1.1;
}
function wholeGenomeGb(gb) {
    return Math.max(gb * indexGbPerGb() + 1, gb * indexFileGbPerGb() * 3 + 2);
}
// what the pipeline requests per Gb of chunk (plus 4 GB): chunkGbPerGb()
// in modules/local/miniprot_align.nf
function chunkGbPerGb() {
    const m = miniprotM();
    return m <= 0 ? 22 : m === 1 ? 11 : 6;
}

// warn before a run that can't fit -- in Docker's VM, or in this
// computer's RAM for the conda engine
function updatePreflight() {
    const box = $('#preflight');
    const inDocker = engine() === 'docker';
    const mem = inDocker ? state.docker?.memBytes : state.env?.host?.memBytes;
    const genomes = [files.assembly, mode() === 'manual' ? files.reference : null].filter(Boolean);
    if (!mem || !genomes.length) { box.hidden = true; return; }
    const gb = Math.max(...genomes.map((f) => (f.path.endsWith('.gz') ? 3.3 : 1) * f.bytes / 1e9));
    const memGb = mem / 2 ** 30;
    const chunk = parseFloat($('#chunk').value);
    const need = chunk > 0 ? Math.min(chunk, gb) * chunkGbPerGb() + 4 : wholeGenomeGb(gb);
    if (need <= memGb) { box.hidden = true; return; }
    const fit = Math.floor(((memGb - 4) / chunkGbPerGb()) * 10) / 10;
    box.hidden = false;
    box.textContent = `The largest genome is about ${gb.toFixed(2)} Gb: miniprot needs about ${need.toFixed(0)} GB of memory, `
        + `but ${inDocker ? 'Docker has' : 'this computer has'} ${memGb.toFixed(1)} GB. `
        + `${inDocker ? 'Raise Docker Desktop\'s memory limit, or split' : 'Split'} the genome into chunks (Options → Memory) `
        + `of ${fit > 0 ? fit : 'a smaller size'} Gb or less (close to, but not identical to, a whole-genome run).`;
}
$('#chunk').addEventListener('input', updatePreflight);
$('[name=miniprot_m]').addEventListener('input', updatePreflight);

// ---------- the pipeline's parameter schema ----------

// nextflow_schema.json, flattened to { name: property }: the "?" tips'
// text, placeholders' defaults, the rank list, and numbers' limits
let schema = {};

// tips whose schema text is written for the command line (--flags, "the
// target", a bare --miniprot_chunk_gb), in the form's own words
const GUI_HELP = {
    reference_accession: 'Use exactly this NCBI assembly as the reference (a GCA_ or GCF_ accession), at any assembly level. '
        + 'When given, it is used instead of the species above, and the proteome then preferably comes from its species.',
    max_rank: 'How far up the taxonomy to look before giving up. The search starts at your genome\'s species and moves '
        + 'outwards (genus, family, …), stopping at this rank.',
    exclude_target: 'Off: a same-species reference or proteome is kept when it\'s chromosome-level or better, e.g. a second '
        + 'assembly of the same organism. On: always pick another species.',
    miniprot_chunk_gb: 'Align against pieces of the genome of about this many Gb, instead of all of it at once, to need less '
        + 'memory (about 6 GB per Gb of chunk, plus 4 GB; 11 with index sparsity 1). Not identical to a whole-genome run: about 2% of proteins get a '
        + 'different best hit, and small blocks can differ. Leave it empty when the genome fits.',
};

async function applySchema() {
    const s = await window.qs.getSchema();
    schema = Object.assign({}, ...Object.values(s.$defs || {}).map((d) => d.properties || {}));
    document.querySelectorAll('.help[data-param]').forEach((btn) => {
        const p = schema[btn.dataset.param] || {};
        const text = [GUI_HELP[btn.dataset.param] || [p.description, p.help_text], p.default !== undefined && `Default: ${p.default}.`]
            .flat().filter(Boolean).join(' ');
        btn.dataset.help = text;
        btn.setAttribute('aria-label', text);
    });
    document.querySelectorAll('#form input[name]').forEach((input) => {
        const p = schema[input.name];
        if (p && p.default !== undefined && typeof p.default !== 'boolean' && !input.placeholder) input.placeholder = String(p.default);
    });
    const rank = schema.max_rank;
    $('select[name=max_rank]').replaceChildren(...rank.enum.map((r) => new Option(r, r, false, r === rank.default)));
}

// a typed value against its schema property: a message, or null if it's fine
function checkNumber(name, value) {
    const p = schema[name];
    if (!p) return null;
    const types = [].concat(p.type);
    const label = document.querySelector(`#form [name=${name}]`).closest('label').firstChild.textContent.trim();
    const n = Number(value);
    if (types.includes('integer') && !(/^-?\d+$/.test(value))) return `${label} must be a whole number.`;
    if ((types.includes('number') || types.includes('integer')) && !Number.isFinite(n)) return `${label} must be a number.`;
    if (p.minimum !== undefined && n < p.minimum) return `${label} must be at least ${p.minimum}.`;
    if (p.exclusiveMinimum !== undefined && n <= p.exclusiveMinimum) return `${label} must be more than ${p.exclusiveMinimum}.`;
    if (p.maximum !== undefined && n > p.maximum) return `${label} must be at most ${p.maximum}.`;
    return null;
}

// ---------- the run ----------

// the Options section's fields, each named after its pipeline parameter.
// No chaining parameters: the result page re-chains with any values.
const ADVANCED = ['min_seq_size', 'min_asm_gap', 'miniprot_m', 'miniprot_l', 'miniprot_chunk_gb'];

function collectForm() {
    const fd = new FormData($('#form'));
    const form = { engine: engine(), outdir, assembly: files.assembly?.path, resume: fd.get('resume') === 'on' };
    for (const k of ADVANCED) {
        const v = String(fd.get(k) || '').trim();
        if (v) form[k] = v;
    }
    if (mode() === 'manual') {
        form.reference = files.reference?.path;
        if (!proteomeFromNcbi) form.proteome = files.proteome?.path;
    }
    if (mode() === 'chosen') {
        const accession = String(fd.get('reference_accession') || '').trim();
        if (accession) form.reference_accession = accession;
        else form.reference_taxid = String(fd.get('reference_taxid') || '').trim();
    }
    if (needsOrganism()) {
        form.taxid = String(fd.get('taxid') || '').trim();
        form.max_rank = fd.get('max_rank');
        form.exclude_target = fd.get('exclude_target') === 'on';
    }
    return form;
}

// "is not a taxid" / "NCBI has no taxon", from a picker's last check
function taxonProblem(picker, taxid) {
    if (picker.state.status === 'invalid') return `"${taxid}" is not a taxid: NCBI taxids are positive whole numbers.`;
    if (picker.state.status === 'unknown') return `NCBI has no taxon ${taxid}. Search by name to find the right one.`;
    return null;
}

// what stops a run before it starts, as one sentence, or null
function validate(form) {
    if (!state.env?.nextflow?.ok) return state.setup === 'running' ? 'The tools are still being set up.' : 'The tools aren\'t ready: see Settings.';
    if (state.runs.some((r) => r.status === 'running')) return 'A run is in progress: wait for it, or cancel it.';
    if (form.engine === 'docker' && !state.docker?.ok) return `${state.docker?.message || 'Docker is not available'}: start it, or use Conda.`;
    if (!form.assembly) return 'Add your genome to start.';
    if (mode() === 'manual' && !form.reference) return 'Add a reference genome to compare with.';
    if (mode() === 'manual' && !proteomeFromNcbi && !form.proteome) return 'Add a proteome, or find one on NCBI.';
    const LABELS = { assembly: 'Your genome', reference: 'The reference genome', proteome: 'The proteome' };
    const given = ['assembly', ...(mode() === 'manual' ? ['reference', ...(proteomeFromNcbi ? [] : ['proteome'])] : [])];
    const notFasta = given.filter((k) => files[k]?.kind === 'other');
    if (notFasta.length) return `${LABELS[notFasta[0]]} doesn't look like a FASTA file.`;
    if (mode() === 'chosen') {
        if (form.reference_accession) {
            if (assembly.status === 'invalid') return 'The exact assembly isn\'t an assembly accession (GCA_… or GCF_…).';
            if (assembly.status === 'unknown') return `NCBI has no assembly ${form.reference_accession}.`;
        } else {
            if (!form.reference_taxid) return 'Pick the species to compare with, or give an exact assembly.';
            const bad = taxonProblem(referenceTaxon, form.reference_taxid);
            if (bad) return `Reference: ${bad}`;
        }
    }
    if (needsOrganism()) {
        if (!form.taxid) return 'Enter your genome\'s species (a name or an NCBI taxid).';
        const bad = taxonProblem(organism, form.taxid);
        if (bad) return bad;
    }
    for (const k of ADVANCED) {
        const bad = form[k] !== undefined && checkNumber(k, form[k]);
        if (bad) return bad;
    }
    if (!form.outdir) return 'Choose where to save the run.';
    if (outdirInfo?.unreadable || outdirInfo?.writable === false) return 'The folder to save to can\'t be used (see Save to).';
    return null;
}

// the footer's message and button, as things stand (not an error yet:
// errors show in red only after Start run is pressed)
function refreshForm(error = null) {
    const msg = $('#form-msg');
    const blocked = validate(collectForm());
    msg.textContent = error || blocked || 'Ready to start.';
    msg.className = `form-msg ${error ? 'bad' : ''}`;
    $('#btn-run').disabled = !!blocked;
}

$('#form').addEventListener('submit', async (e) => {
    e.preventDefault();
    const form = collectForm();
    if (form.engine === 'docker') await refreshDocker();
    if (needsOrganism()) {
        organism.check();
        await organism.pending;
    }
    if (mode() === 'chosen') {
        if (form.reference_accession) {
            checkAccession();
            await assemblyCheck;
        } else {
            referenceTaxon.check();
            await referenceTaxon.pending;
        }
    }
    const err = validate(form);
    if (err) return refreshForm(err);
    // anything from NCBI fails minutes in without it (datasets retries 11
    // times first); say so now instead
    if (needsOrganism() && !(await window.qs.checkNetwork()).ncbi) {
        return refreshForm('Can\'t reach NCBI, which this run needs: connect, or compare with your own files.');
    }
    $('#btn-run').disabled = true;
    try {
        const targetSpecies = needsOrganism() && organism.state.status === 'found' ? organism.state.name : '';
        const id = await window.qs.startRun(form, { targetSpecies });
        // the next run starts from a blank form, in a folder of its own
        resetForm();
        showRun(id);
    } catch (ex) {
        refreshForm(cleanIpcError(ex));
    }
});

// the heading of a blank form, as index.html has it
const FORM_HEAD = [$('#form-title').textContent, $('#form-sub').textContent];

// A blank form for the next run: no inputs or folder. The comparison mode,
// engine and options stay as they were.
function resetForm() {
    for (const key of Object.keys(files)) clearFile(key);
    organism.set('', '');
    referenceTaxon.set('', '');
    $('#ref-accession').value = '';
    checkAccession();
    for (const sel of ['#taxon-results', '#ref-results']) $(sel).hidden = true;
    for (const sel of ['#search-status', '#ref-search-status']) setStatus(sel, null);
    showAccessionRow(false);
    dropSuggestion();
    outdir = null;
    outdirInfo = null;
    outdirChosen = false;
    $('#path-outdir').textContent = PATH_EMPTY;
    $('#path-outdir').title = '';
    $('#btn-subfolder').hidden = true;
    $('#resume-row').hidden = true;
    document.querySelector('[name=resume]').checked = false;
    setStatus('#outdir-status', null);
    prefilled = false;
    $('#form-title').textContent = FORM_HEAD[0];
    $('#form-sub').textContent = FORM_HEAD[1];
    updatePreflight();
    refreshForm();
}

// "Run again" (a finished run) or "Edit run" (one that stopped): the form
// as that run had it, in a new folder, its heading naming the run
async function prefillForm(r) {
    resetForm();
    prefilled = true;
    $('#form-title').textContent = r.status === 'finished' ? 'Run again' : 'Edit run';
    $('#form-sub').textContent = `As “${r.title}” had it. Change what you need, then start it: it runs in a new folder.`;
    const f = r.form;
    const m = f.reference ? 'manual' : f.reference_taxid || f.reference_accession ? 'chosen' : 'auto';
    proteomeFromNcbi = m === 'manual' && !f.proteome;
    document.querySelector(`input[name=mode][value=${m}]`).checked = true;
    showMode();
    for (const key of ['assembly', 'reference', 'proteome']) {
        if (!f[key]) continue;
        try {
            setFile(key, await window.qs.inspectFile(f[key]));
        } catch (e) {
            // EPERM: there, but macOS's privacy settings keep the app out
            setStatus(`#status-${key}`, 'bad', /EPERM|EACCES/.test(String(e.message))
                ? `macOS didn't let the app open ${baseName(f[key])}: choose it again.`
                : `${baseName(f[key])} isn't where it was any more: choose it again.`);
        }
    }
    if (f.taxid) organism.set(f.taxid, r.targetSpecies);
    if (f.reference_taxid) referenceTaxon.set(f.reference_taxid, r.found?.reference?.species);
    $('#ref-accession').value = f.reference_accession || '';
    showAccessionRow(!!f.reference_accession);
    checkAccession();
    if (f.max_rank) document.querySelector('[name=max_rank]').value = f.max_rank;
    document.querySelector('[name=exclude_target]').checked = !!f.exclude_target;
    for (const k of ADVANCED) document.querySelector(`[name=${k}]`).value = f[k] || '';
    document.querySelector(`input[name=engine][value=${f.engine || 'conda'}]`).click();
    if (ADVANCED.some((k) => f[k]) || f.engine === 'docker') $('#options').open = true;
    outdirChosen = false;
    suggestOutdir(true);
}

$('#form').addEventListener('input', () => refreshForm());
