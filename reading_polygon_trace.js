import {prepareDataset, makeFrame, drawView} from "./polygon_trace_render.js";
import {LIMIT_MS, POSITION_TOLERANCE, assignTrials, buildReference, grade, summarize} from "./polygon_trace_scoring.mjs";

const $ = id => document.getElementById(id);
const dir = "results/experiments/visnotes_polygon_trace_01/";
const svg = $("stimulus");
let data, trials, record, storageKey, reference, picked = null, timer = null;

const requestedDataset = new URLSearchParams(location.search).get("dataset");
if (["original", "dblp"].includes(requestedDataset)) $("dataset").value = requestedDataset;
function syncViewerLink() { $("viewer-link").href = "viewer_polygon_trace.html?dataset=" + $("dataset").value; }
$("dataset").addEventListener("change", syncViewerLink);
syncViewerLink();

function status(message) { $("status").textContent = message; }

function writeRecord() { localStorage.setItem(storageKey, JSON.stringify(record)); }

async function load(path) {
    const response = await fetch(dir + path);
    if (!response.ok) throw new Error(path + " を取得できません。リポジトリ直下からHTTPサーバーを起動してください。");
    return response;
}

async function hexDigest(buffer) {
    return [...new Uint8Array(await crypto.subtle.digest("SHA-256", buffer))]
        .map(b => b.toString(16).padStart(2, "0")).join("");
}

$("start").addEventListener("click", async () => {
    const dataset = $("dataset").value, participant = $("participant").value.trim(), group = Number($("group").value);
    if (!participant) { status("氏名を含まない参加者コードを入力してください。"); return; }
    $("start").disabled = true;
    try {
        const [raw, frozen] = await Promise.all([
            load(dataset + ".json").then(r => r.arrayBuffer()), load("reading-items.json").then(r => r.json()),
        ]);
        const items = frozen.datasets[dataset];
        const fingerprint = await hexDigest(raw);
        if (fingerprint !== items.sha256) throw new Error("問題の作成時と異なる入力です。");
        const itemFingerprint = await hexDigest(new TextEncoder().encode(JSON.stringify(items.items)));
        data = prepareDataset(JSON.parse(new TextDecoder().decode(raw)));
        storageKey = "visnotes-polygon-reading-v1:" + JSON.stringify([dataset,participant]);
        const saved = localStorage.getItem(storageKey);
        record = saved ? JSON.parse(saved) : {
            schema:1, dataset, participant, group, fingerprint, itemFingerprint,
            svgUnits:[700,520], elevationDegrees:35, limitMs:LIMIT_MS, tolerance:POSITION_TOLERANCE,
            startedAt:new Date().toISOString(), responses:[], activeSince:null,
        };
        if (record.schema !== 1 || record.fingerprint !== fingerprint || record.itemFingerprint !== itemFingerprint ||
            !Number.isInteger(record.group) || record.group < 0 || record.group > 7 ||
            record.participant !== participant || record.dataset !== dataset || !Array.isArray(record.responses)) {
            throw new Error("保存記録と課題版が一致しません。別の参加者コードを使用してください。");
        }
        trials = assignTrials(data, items.items, record.group, participant + "/" + dataset);
        writeRecord();
        $("setup").hidden = true;
        $("session").hidden = false;
        $("assignment").textContent = (dataset === "dblp" ? "DBLP TVCG" : "original") + " ／ 割付群 " +
            record.group + (saved && record.group !== group ? "（保存済みの割付群で再開）" : "");
        status("");
        if (!saved || record.activeSince !== null) begin();
        else showBreak();
    } catch (error) {
        status(error.message);
    } finally { $("start").disabled = false; }
});

function begin() {
    stopClock();
    const stored = localStorage.getItem(storageKey);
    if (stored) record = JSON.parse(stored);
    const n = record.responses.length;
    if (n >= trials.length) { showBreak(); return; }
    const t = trials[n];
    $("answers").reset();
    $("position-point").disabled = true;
    picked = null;
    $("next").hidden = true;
    $("summary").hidden = true;
    $("trial").hidden = false;
    $("phaseText").textContent = "図中のA・Bについて回答してください。";
    $("progress").textContent = "問題 " + (n + 1) + " / " + trials.length;
    const modes = ["top","layers","firstFit","proposed"];
    const frame = makeFrame(data, {pair:t.pair, focus:true, elevation:35, modes});
    const view = drawView(svg, data, {...t, contextIds:t.context, focus:true, blind:true, elevation:35, frame});
    reference = buildReference(data, t.pair, view);
    if (record.activeSince === null) {
        record.activeSince = Date.now();
        writeRecord();
    }
    status("");
    timer = setInterval(tick, 200);
    tick();
}

function stopClock() { clearInterval(timer); timer = null; }

function tick() {
    if (record.activeSince === null) return;
    const remaining = LIMIT_MS - (Date.now() - record.activeSince);
    if (remaining <= 0) { finish(true); return; }
    $("time").textContent = "残り " + Math.ceil(remaining/1000) + " 秒";
}

function setPoint(x, y) {
    if (record?.activeSince == null || !Number.isFinite(x) || !Number.isFinite(y)) return;
    picked = [Math.min(700, Math.max(0,x)), Math.min(520,Math.max(0,y))];
    $("choice-marker")?.remove();
    const mark = document.createElementNS("http://www.w3.org/2000/svg","g");
    mark.id = "choice-marker";
    mark.setAttribute("transform", "translate(" + picked.join(" ") + ")");
    mark.setAttribute("pointer-events", "none");
    for (const [stroke,width] of [["white",5],["#111",2]]) {
        const path = document.createElementNS(mark.namespaceURI,"path");
        path.setAttribute("d", "M-8 0H8 M0 -8V8");
        path.setAttribute("stroke",stroke);
        path.setAttribute("stroke-width",String(width));
        mark.append(path);
    }
    svg.append(mark);
    $("position-point").disabled = false;
    $("position-point").checked = true;
}

svg.addEventListener("click", e => {
    const transform = svg.getScreenCTM();
    if (!transform) return;
    const p = new DOMPoint(e.clientX,e.clientY).matrixTransform(transform.inverse());
    setPoint(p.x,p.y);
});

svg.addEventListener("keydown", e => {
    const dir = {ArrowLeft:[-1,0],ArrowRight:[1,0],ArrowUp:[0,-1],ArrowDown:[0,1]}[e.key];
    if (!dir) return;
    e.preventDefault();
    const [x,y] = picked ?? [350,260], step = e.shiftKey ? 10 : 2;
    setPoint(x+step*dir[0],y+step*dir[1]);
});

$("answers").addEventListener("change", () => {
    const mark = $("choice-marker");
    if (mark) mark.setAttribute("visibility",$("position-point").checked ? "visible" : "hidden");
});

function finish(timedOut) {
    if (record.activeSince === null) return;
    const saved = JSON.parse(localStorage.getItem(storageKey));
    if (saved && (saved.responses.length !== record.responses.length || saved.activeSince !== record.activeSince)) {
        record = saved;
        showBreak();
        status("別のタブで進んだ記録を読み込みました。");
        return;
    }
    const t = trials[record.responses.length];
    const elapsed = Math.max(0, Date.now() - record.activeSince);
    if (elapsed >= LIMIT_MS) timedOut = true;
    const form = new FormData($("answers"));
    const membership = timedOut ? null : form.get("membership");
    const location = timedOut ? null : form.get("location");
    if (!timedOut && (!membership || !location || (location === "point" && !picked))) {
        status("所属と根拠の位置の両方を選んでください。不明も記録できます。"); return;
    }
    const point = location === "point" ? picked : null;
    const size = svg.getBoundingClientRect();
    const response = {
        trial:record.responses.length + 1, pair:t.pair, representation:t.representation, style:t.style,
        maxDegree:t.maxDegree, crowding:t.crowding,
        status:timedOut ? "timeout" : "answered", elapsedMs:timedOut ? LIMIT_MS : elapsed,
        membership, location, point, confidence:!timedOut && $("confidence").value ? Number($("confidence").value) : null,
        widthCssPx:size.width, heightCssPx:size.height, ...grade(reference, membership, location, point),
    };
    record.responses.push(response);
    record.activeSince = null;
    if (record.responses.length === trials.length) record.completedAt = new Date().toISOString();
    writeRecord();
    showBreak();
}

function showBreak() {
    stopClock();
    $("trial").hidden = true;
    svg.replaceChildren();
    $("time").textContent = "";
    $("progress").textContent = record.responses.length + " / " + trials.length + " 問を記録";
    const complete = record.responses.length === trials.length;
    $("next").hidden = complete;
    $("summary").hidden = !complete;
    $("phaseText").textContent = complete ? "終了しました。「記録を保存」で結果のJSONをダウンロードできます。" :
        "回答を保存しました。準備ができたら次の問題に進んでください。";
    if (complete) {
        const s = summarize(record.responses).total;
        $("summary").textContent = "所属判断の正解 " + s.membershipCorrect + " 問 ／ 所属と位置の両方が正解 " +
            s.jointCorrect + " 問 ／ 不明 " + s.unknown + " 問 ／ 時間切れ " + s.timedOut + " 問";
    }
    status("");
}

$("next").addEventListener("click", begin);
$("answers").addEventListener("submit", e => { e.preventDefault(); finish(false); });
$("export").addEventListener("click", () => {
    const payload = {...record, exportedAt:new Date().toISOString(), plannedTrials:trials.length, scores:summarize(record.responses)};
    const url = URL.createObjectURL(new Blob([JSON.stringify(payload,null,2)],{type:"application/json"}));
    const a = document.createElement("a");
    a.href = url; a.download = "polygon-reading-" + record.dataset + "-" + new Date().toISOString().replaceAll(":","-") + ".json";
    a.click(); setTimeout(() => URL.revokeObjectURL(url), 15000);
});
