import {prepareDataset} from "../../polygon_trace_render.js";
import {grade, POSITION_TOLERANCE} from "../../polygon_trace_scoring.mjs";
import {drawSharing, drawTracing} from "./reading_render.js";
import {assignTrials, AZIMUTH, ELEVATION, LIMIT_MS, equalChoices, itemKey, summarize, tracingTruth} from "./protocol.mjs";

const $ = id => document.getElementById(id);
const oldResults = "../../results/experiments/visnotes_polygon_trace_01/";
const results = "../../results/experiments/visnotes_agenda_d_01/";
const itemsPath = dataset => results + (dataset === "original" ? "internal/" : "") + "items.json";
const svg = $("stimulus");
const size = [700, 520];
const forms = ["decision", "position", "tracing"];
let data, trials, incidence, record, stored, storageKey, timer, reference, picked;

function status(message) { $("status").textContent = message; }

fetch(itemsPath("original"), {method: "HEAD"}).then(response => {
    const option = $("dataset").querySelector('[value="original"]');
    option.hidden = option.disabled = !response.ok;
}).catch(() => {});

async function fetchBytes(path) {
    const response = await fetch(path);
    if (!response.ok) throw Error("課題データを取得できません。HTTPサーバーと入力ファイルを確認してください。");
    return response.arrayBuffer();
}

async function digest(bytes) {
    const bytesHash = await crypto.subtle.digest("SHA-256", bytes);
    return Array.from(new Uint8Array(bytesHash), value => value.toString(16).padStart(2, "0")).join("");
}

function save(next) {
    if (localStorage.getItem(storageKey) !== stored) {
        window.clearInterval(timer);
        $("trial").hidden = true;
        $("next").hidden = true;
        status("別のタブで同じ記録が更新されました。このページを開き直して再開してください。");
        return false;
    }
    try {
        const packed = JSON.stringify(next);
        localStorage.setItem(storageKey, packed);
        record = next;
        stored = packed;
        return true;
    } catch (error) {
        status("記録を保存できません。ブラウザの保存設定を確認してください。" + error.message);
        return false;
    }
}

$("enrol").addEventListener("submit", async event => {
    event.preventDefault();
    const participant = $("participant").value.trim();
    if (!participant) { status("氏名を含まない参加者コードを入力してください。"); return; }
    const dataset = $("dataset").value;
    const group = Number($("group").value);
    $("start").disabled = true;
    try {
        if (!crypto.subtle) throw Error("localhost または HTTPS で課題を開いてください。");
        const [raw, itemsBytes] = await Promise.all([fetchBytes(oldResults + dataset + ".json"), fetchBytes(itemsPath(dataset))]);
        const [sha256, itemsSha256] = await Promise.all([digest(raw), digest(itemsBytes)]);
        const decode = bytes => JSON.parse(new TextDecoder().decode(bytes));
        const bundle = decode(itemsBytes);
        if (bundle.protocol !== 2 || sha256 !== bundle.datasets[dataset]?.sha256) {
            throw Error("配置または課題の版が一致しません。");
        }
        data = prepareDataset(decode(raw));
        incidence = new Map([...data.edges].map(([id, edge]) => [id, edge.members]));
        storageKey = "visnotes-reading-9287:" + JSON.stringify([dataset, participant]);
        stored = localStorage.getItem(storageKey);
        const existing = stored && JSON.parse(stored);
        const initial = existing || {schema: 2, dataset, participant, group, sha256, itemsSha256,
            azimuth: AZIMUTH, elevation: ELEVATION, svgUnits: size, limitMs: LIMIT_MS,
            tolerance: POSITION_TOLERANCE, startedAt: new Date().toISOString(), responses: [], active: null};
        if (initial.schema !== 2 || initial.dataset !== dataset || initial.participant !== participant ||
            initial.itemsSha256 !== itemsSha256 || initial.sha256 !== sha256) throw Error("保存記録の版が異なります。");
        trials = assignTrials(bundle.datasets[dataset], incidence, initial.group);
        if (!save(initial)) return;
        $("setup").hidden = true;
        $("session").hidden = false;
        if (!existing || record.active) begin();
        else showBreak();
        if (existing && existing.group !== group) status("保存済みの割付群で再開しました。");
    } catch (error) { status(error.message); }
    finally { $("start").disabled = false; }
});

function currentItem() { return trials[record.responses.length]; }

function showPhase(phase) {
    for (const id of forms) $(id).hidden = id !== phase;
    if (phase === "position") svg.setAttribute("tabindex", "0");
    else svg.removeAttribute("tabindex");
    $("instruction").textContent = {
        decision: "二面の輪郭を見て、同じ頂点を持つか判定してください。",
        position: "判定の根拠となる位置を答えてください。",
        tracing: "紫の柱を起点に、A〜Dのうち柱が接続する面の輪郭をたどってください。",
    }[phase];
    $(phase).querySelector("input:not(:disabled)").focus();
}

function activePhase() {
    if (currentItem().task === "tracing") return "tracing";
    return record.active.decisionAt === undefined ? "decision" : "position";
}

function begin() {
    if (!currentItem()) { showBreak(); return; }
    const item = currentItem();
    for (const id of forms) $(id).reset();
    $("position-point").disabled = true;
    picked = null;
    $("next").hidden = true;
    $("trial").hidden = false;
    if (item.task === "sharing") reference = drawSharing(svg, data, item);
    else drawTracing(svg, data, item);
    if (!record.active) {
        const rect = svg.getBoundingClientRect();
        const active = {key: itemKey(item), presentedAt: Date.now(), widthCssPx: rect.width, heightCssPx: rect.height};
        if (!save({...record, active})) { $("trial").hidden = true; return; }
    }
    if (record.active.key !== itemKey(item)) { status("保存記録の設問番号が一致しません。"); return; }
    const number = record.responses.length;
    $("progress").textContent = item.task === "sharing" ? `共有判定 ${number + 1} / 16` : `柱からの追跡 ${number - 15} / 8`;
    showPhase(activePhase());
    status("");
    window.clearInterval(timer);
    timer = window.setInterval(tick, 150);
    tick();
}

function tick() {
    const remaining = record.active.presentedAt + LIMIT_MS - Date.now();
    $("clock").textContent = "残り " + Math.max(0, Math.ceil(remaining / 1000)) + " 秒";
    if (remaining <= 0) finish("timeout");
}

function observation(statusValue, now, answer = {}) {
    const item = currentItem();
    const {widthCssPx, heightCssPx, key, presentedAt, decision, decisionAt} = record.active;
    const duration = Math.max(0, Math.min(LIMIT_MS, now - presentedAt));
    const base = {trial: record.responses.length + 1, key, task: item.task, style: item.style,
        crowding: item.crowding, presentedAt, durationMs: duration, widthCssPx, heightCssPx};
    if (item.task === "tracing") {
        const truth = tracingTruth(item, incidence);
        return {...base, truth, choices: answer.choices ?? null, status: statusValue,
            elapsedMs: duration, correct: equalChoices(truth, answer.choices)};
    }
    const hasDecision = decisionAt !== undefined;
    const positionMs = hasDecision ? Math.max(0, duration - (decisionAt - presentedAt)) : null;
    const score = grade(reference, decision, answer.position, answer.point);
    return {...base, truth: score.truth, decision: decision ?? null,
        decisionStatus: hasDecision ? "answered" : statusValue, decisionMs: hasDecision ? decisionAt - presentedAt : duration,
        position: answer.position ?? null, point: answer.point ?? null,
        positionStatus: hasDecision ? statusValue : "not-presented", positionMs,
        positionCorrect: score.positionCorrect, positionError: score.positionError,
        projectedOverlap: score.projectedOverlap};
}

function finish(statusValue, answer = {}, now = Date.now()) {
    if (!record?.active) return;
    const timedOut = now - record.active.presentedAt >= LIMIT_MS;
    const row = observation(timedOut ? "timeout" : statusValue, now, timedOut ? {} : answer);
    const responses = [...record.responses, row];
    const complete = responses.length === trials.length ? {completedAt: new Date(now).toISOString()} : {};
    window.clearInterval(timer);
    if (save({...record, ...complete, active: null, responses})) showBreak();
}

function showBreak() {
    $("trial").hidden = true;
    $("next").hidden = !currentItem();
    $("clock").textContent = "";
    $("progress").textContent = `${record.responses.length} / ${trials.length} 問を記録`;
    const transition = record.responses.length === 16;
    $("instruction").textContent = !currentItem() ? "終了しました。「記録を保存」でJSONをダウンロードできます。"
        : transition ? "共有判定が終わりました。次は柱から面をたどる課題です。"
        : "回答を保存しました。準備ができたら次の問題に進んでください。";
    if (currentItem()) $("next").focus();
    else $("export").focus();
    status("");
}

function pick(x, y) {
    if (!record?.active || activePhase() !== "position") return;
    picked = [Math.min(size[0], Math.max(0, x)), Math.min(size[1], Math.max(0, y))];
    $("picked-point")?.remove();
    const mark = document.createElementNS(svg.namespaceURI, "path");
    mark.id = "picked-point";
    mark.setAttribute("d", "M-7 0H7 M0 -7V7");
    mark.setAttribute("stroke", "#141b1b");
    mark.setAttribute("stroke-width", "2.5");
    mark.setAttribute("pointer-events", "none");
    mark.setAttribute("transform", `translate(${picked.join(" ")})`);
    svg.append(mark);
    $("position-point").disabled = false;
    $("position-point").checked = true;
}

svg.addEventListener("click", event => {
    const matrix = svg.getScreenCTM();
    if (!matrix) return;
    const point = new DOMPoint(event.clientX, event.clientY).matrixTransform(matrix.inverse());
    pick(point.x, point.y);
});
svg.addEventListener("keydown", event => {
    const direction = {ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, -1], ArrowDown: [0, 1]}[event.key];
    if (!direction) return;
    event.preventDefault();
    const [x, y] = picked ?? size.map(n => n / 2);
    const step = event.shiftKey ? 10 : 2;
    pick(x + step * direction[0], y + step * direction[1]);
});

$("next").addEventListener("click", begin);
$("decision").addEventListener("submit", event => {
    event.preventDefault();
    if (!record.active || activePhase() !== "decision") return;
    const now = Date.now();
    const decision = new FormData(event.currentTarget).get("decision");
    if (!decision) return;
    if (now - record.active.presentedAt >= LIMIT_MS) { finish("timeout", {}, now); return; }
    if (save({...record, active: {...record.active, decision, decisionAt: Math.max(record.active.presentedAt, now)}})) {
        showPhase("position");
    }
});
$("position").addEventListener("change", () => {
    $("picked-point")?.setAttribute("visibility", $("position-point").checked ? "visible" : "hidden");
});
$("position").addEventListener("submit", event => {
    event.preventDefault();
    if (!record.active || activePhase() !== "position") return;
    const position = new FormData(event.currentTarget).get("position");
    if (!position || (position === "point" && !picked)) return;
    finish("answered", {position, point: position === "point" ? picked : null});
});
$("tracing").addEventListener("submit", event => {
    event.preventDefault();
    if (!record.active || activePhase() !== "tracing") return;
    const choices = new FormData(event.currentTarget).getAll("face").map(Number);
    if (!choices.length) { status("面を選ぶか、不明を選んでください。"); return; }
    finish("answered", {choices});
});
$("unsure").addEventListener("click", () => finish("unknown"));
$("export").addEventListener("click", () => {
    if (localStorage.getItem(storageKey) !== stored) {
        status("別のタブで記録が更新されました。ページを開き直してください。");
        return;
    }
    const now = Date.now();
    const observations = [...record.responses];
    if (record.active) {
        const statusValue = now - record.active.presentedAt >= LIMIT_MS ? "timeout" : "interrupted";
        observations.push(observation(statusValue, now));
    }
    const payload = {...record, observations, statistics: summarize(observations), plannedTrials: trials.length,
        exportedAt: new Date(now).toISOString()};
    const url = URL.createObjectURL(new Blob([JSON.stringify(payload, null, 2)], {type: "application/json"}));
    const link = document.createElement("a");
    link.href = url;
    link.download = `polygon-reading-${record.dataset}-${now}.json`;
    link.click();
    window.setTimeout(() => URL.revokeObjectURL(url), 15_000);
});
