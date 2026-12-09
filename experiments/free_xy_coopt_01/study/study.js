import {
    assignTrials,
    AZIMUTH_DEG,
    CANDIDATE_STYLES,
    computeNasaTlxScore,
    CONDITION_UI_LABELS,
    crowdingForCondition,
    ELEVATION_DEG,
    groupFromParticipantId,
    itemKey,
    LIMIT_MS,
    membershipTruth,
    NASA_TLX_DIMENSIONS,
    POSITION_TOLERANCE_PX,
    prepareStudyDataset,
    sharingContextForCondition,
    SVG_HEIGHT,
    SVG_WIDTH,
    tracingCandidatesForCondition,
    tracingContextForCondition,
    tracingTruth,
} from "./study_protocol.js";
import {
    computePracticeFeedbackGeometry,
    drawSharingStimulus,
    drawTracingStimulus,
} from "./study_render.js";

const $ = (id) => document.getElementById(id);
const svg = $("stimulus");

const state = {
    bundle: null,
    itemsSha256: null,
    datasetSha256: null,
    data: null,
    trials: [],
    practiceTrials: [],
    storageKey: null,
    serialized: null,
    record: null,
    timerId: null,
    pickedPoint: null,
};

function setStatus(msg) {
    $("status-message").textContent = msg ?? "";
}

async function fetchBuffer(path) {
    const res = await fetch(path);
    if (!res.ok) throw new Error(`ファイルを取得できません (${path}: ${res.status})`);
    return res.arrayBuffer();
}

async function sha256Hex(buffer) {
    if (window.crypto?.subtle) {
        const digest = await crypto.subtle.digest("SHA-256", buffer);
        return Array.from(new Uint8Array(digest), (b) => b.toString(16).padStart(2, "0")).join("");
    }
    throw new Error("Web Crypto API (HTTPS または localhost) が必要です。");
}

function saveRecord(next) {
    if (state.storageKey && localStorage.getItem(state.storageKey) !== state.serialized) {
        window.clearInterval(state.timerId);
        $("trial-grid").hidden = true;
        $("tlx-card").hidden = true;
        setStatus("別のタブで同一 ID の記録が更新されました。ページを再読み込みして再開してください。");
        return false;
    }
    const packed = JSON.stringify(next);
    localStorage.setItem(state.storageKey, packed);
    state.record = next;
    state.serialized = packed;
    return true;
}

function resolveStorageKey(datasetName, participantId) {
    return `free-xy-study-01:${datasetName}:${participantId}`;
}

function updateResumeNotice() {
    const pid = $("participant-input").value.trim();
    const notice = $("resume-notice");
    if (!pid || !state.bundle) {
        notice.hidden = true;
        return;
    }
    const existingRaw = localStorage.getItem(resolveStorageKey(state.bundle.dataset, pid));
    if (!existingRaw) {
        notice.hidden = true;
        return;
    }
    try {
        const existing = JSON.parse(existingRaw);
        if (existing.itemsSha256 === state.itemsSha256) {
            const stageNote = existing.stage === "tlx" ? " / NASA-TLX 入力待ち" : existing.stage === "complete" ? " / 完了済み" : "";
            notice.textContent = `保存済みセッションが見つかりました（群 ${existing.group} / 完了 ${existing.responses.length} / 24 問${stageNote}）。続きから再開します。`;
            notice.hidden = false;
            return;
        }
    } catch {
        // Ignore corrupted entry
    }
    notice.hidden = true;
}

function buildTlxFormDimensions() {
    const container = $("tlx-dimensions-container");
    container.replaceChildren();
    for (const dim of NASA_TLX_DIMENSIONS) {
        const card = document.createElement("div");
        card.className = "tlx-item";

        const head = document.createElement("div");
        head.className = "tlx-item-head";
        const title = document.createElement("strong");
        title.textContent = dim.label;
        const valSpan = document.createElement("span");
        valSpan.className = "tlx-value";
        valSpan.id = `tlx-val-${dim.key}`;
        valSpan.textContent = "50";
        head.append(title, valSpan);

        const prompt = document.createElement("p");
        prompt.className = "tlx-prompt";
        prompt.textContent = dim.prompt;

        const row = document.createElement("div");
        row.className = "tlx-slider-row";
        const lowLbl = document.createElement("span");
        lowLbl.textContent = `0: ${dim.low}`;
        const input = document.createElement("input");
        input.type = "range";
        input.id = `tlx-input-${dim.key}`;
        input.name = dim.key;
        input.min = "0";
        input.max = "100";
        input.step = "5";
        input.value = "50";
        input.addEventListener("input", () => {
            valSpan.textContent = input.value;
        });
        const highLbl = document.createElement("span");
        highLbl.textContent = `100: ${dim.high}`;
        row.append(lowLbl, input, highLbl);

        card.append(head, prompt, row);
        container.append(card);
    }
}

async function boot() {
    buildTlxFormDimensions();
    try {
        const itemsBuf = await fetchBuffer("items.json");
        const itemsSha = await sha256Hex(itemsBuf);
        const bundle = JSON.parse(new TextDecoder().decode(itemsBuf));
        const dataBuf = await fetchBuffer(bundle.datasetPath);
        const dataSha = await sha256Hex(dataBuf);
        if (dataSha !== bundle.datasetSha256) {
            throw new Error("データセットの SHA-256 が一致しません。");
        }
        const rawDataset = JSON.parse(new TextDecoder().decode(dataBuf));
        const data = prepareStudyDataset(rawDataset);

        state.bundle = bundle;
        state.itemsSha256 = itemsSha;
        state.datasetSha256 = dataSha;
        state.data = data;

        const pracShare = bundle.practice.sharing[0];
        const pracTrace = bundle.practice.tracing[0];
        const pracCond = "joint_free_xy_25d";
        state.practiceTrials = [
            {
                ...pracShare,
                task: "sharing",
                condition: pracCond,
                context: sharingContextForCondition(pracShare, pracCond),
                crowding: crowdingForCondition(pracShare, pracCond),
                isPractice: true,
            },
            {
                ...pracTrace,
                task: "tracing",
                condition: pracCond,
                candidates: tracingCandidatesForCondition(pracTrace, pracCond),
                context: tracingContextForCondition(pracTrace, pracCond),
                crowding: crowdingForCondition(pracTrace, pracCond),
                isPractice: true,
            },
        ];
        updateResumeNotice();
    } catch (err) {
        setStatus(err.message);
        $("start-btn").disabled = true;
    }
}

function buildLegend(trial) {
    const box = $("legend-box");
    box.replaceChildren();
    const items = trial.task === "sharing"
        ? [
            { cls: "sw-a", text: "A（青・実線 ○）" },
            { cls: "sw-b", text: "B（橙・破線 □）" },
        ]
        : [
            { dot: true, text: trial.condition === "planar_2d" ? "起点ソケット" : "起点柱の接触ソケット" },
            { cls: "sw-a", text: "A" },
            { cls: "sw-b", text: "B" },
            { cls: "sw-c", text: "C" },
            { cls: "sw-d", text: "D" },
        ];
    for (const entry of items) {
        const span = document.createElement("span");
        span.className = "legend-item";
        const mark = document.createElement("span");
        mark.className = entry.dot ? "socket-dot" : `swatch ${entry.cls}`;
        span.append(mark, document.createTextNode(entry.text));
        box.append(span);
    }
}

function activeMainItem() {
    return state.trials[state.record.responses.length] ?? null;
}

function currentTrial() {
    if (state.record.stage === "practice") {
        return state.practiceTrials[state.record.practiceResponses.length] ?? null;
    }
    return activeMainItem();
}

function activeSubPhase(trial) {
    if (trial.task === "tracing") return "tracing";
    if (!state.record.active || state.record.active.decision == null) return "decision";
    return "position";
}

function showControlForm(subPhase, trial) {
    for (const fid of ["decision-form", "position-form", "tracing-form"]) {
        $(fid).hidden = fid !== `${subPhase}-form`;
    }
    svg.classList.toggle("clickable", subPhase === "position");
    if (subPhase === "position") {
        svg.setAttribute("tabindex", "0");
        const decision = state.record.active?.decision;
        $("position-prompt").textContent = decision === "shared"
            ? "「共有する」と判断した共有頂点の位置を図上でクリックしてください。"
            : "「共有しない」と判断した根拠位置（重なり付近）をクリックするか、「この表示では交差しない」を選んでください。";
    } else {
        svg.removeAttribute("tabindex");
    }

    $("instruction-text").textContent = {
        decision: "A（青）と B（橙）は同じ頂点（共著者）を共有しますか？",
        position: "判定の根拠となる図上の位置を指定してください。",
        tracing: trial.condition === "planar_2d"
            ? "紫の白抜きソケット（頂点）に接続している候補面（A〜D）をすべて選んでください。"
            : "紫の柱にある白抜き接触ソケットから、接続している候補面（A〜D）をすべて選んでください。",
    }[subPhase];

    buildLegend(trial);
    const firstInput = $(`${subPhase}-form`).querySelector("input:not(:disabled)");
    firstInput?.focus();
}

function renderTrial(trial) {
    $("transition-card").hidden = true;
    $("tlx-card").hidden = true;
    $("trial-grid").hidden = false;
    for (const fid of ["decision-form", "position-form", "tracing-form"]) {
        $(fid).reset();
    }
    $("position-point").disabled = true;
    $("position-point-label").textContent = "図上をクリックして位置を選択";
    state.pickedPoint = null;
    $("picked-point")?.remove();

    const isPractice = Boolean(trial.isPractice);
    const pill = $("phase-pill");
    pill.textContent = isPractice ? "練習" : "本番";
    pill.className = `phase-pill ${isPractice ? "practice" : "main"}`;

    if (isPractice) {
        $("progress-label").textContent = `練習 ${state.record.practiceResponses.length + 1} / ${state.practiceTrials.length}`;
    } else {
        const idx = state.record.responses.length;
        $("progress-label").textContent = trial.task === "sharing"
            ? `共有判定 ${idx + 1} / 16`
            : `柱からの追跡 ${idx - 15} / 8`;
    }
    $("view-mode-label").textContent = `表示: ${CONDITION_UI_LABELS[trial.condition]}`;

    if (trial.task === "sharing") {
        drawSharingStimulus(svg, state.data, trial, trial.condition);
    } else {
        drawTracingStimulus(svg, state.data, trial, trial.condition);
    }

    if (!state.record.active) {
        const rect = svg.getBoundingClientRect();
        const active = {
            key: itemKey(trial),
            task: trial.task,
            condition: trial.condition,
            isPractice,
            presentedAt: Date.now(),
            widthCssPx: rect.width || SVG_WIDTH,
            heightCssPx: rect.height || SVG_HEIGHT,
        };
        if (!saveRecord({ ...state.record, active })) {
            $("trial-grid").hidden = true;
            return;
        }
    }

    showControlForm(activeSubPhase(trial), trial);
    startClock(trial);
}

function startClock(trial) {
    window.clearInterval(state.timerId);
    const clock = $("clock-label");
    if (trial.isPractice) {
        clock.textContent = "練習（時間制限なし）";
        clock.className = "clock";
        return;
    }
    const tick = () => {
        if (!state.record?.active) return;
        const elapsed = Date.now() - state.record.active.presentedAt;
        const remainMs = Math.max(0, LIMIT_MS - elapsed);
        const sec = Math.ceil(remainMs / 1000);
        clock.textContent = `残り ${sec} 秒`;
        clock.className = sec <= 5 ? "clock danger" : sec <= 15 ? "clock warning" : "clock";
        if (remainMs <= 0) {
            handleTimeout();
        }
    };
    tick();
    state.timerId = window.setInterval(tick, 150);
}

function buildObservation(trial, active, now, overrideStatus, extra = {}) {
    const durationMs = trial.isPractice
        ? Math.max(0, now - active.presentedAt)
        : Math.min(LIMIT_MS, Math.max(0, now - active.presentedAt));

    const base = {
        trial: trial.isPractice ? state.record.practiceResponses.length + 1 : state.record.responses.length + 1,
        key: itemKey(trial),
        task: trial.task,
        condition: trial.condition,
        crowding: trial.crowding,
        presentedAt: active.presentedAt,
        durationMs,
        widthCssPx: active.widthCssPx,
        heightCssPx: active.heightCssPx,
    };

    if (trial.task === "sharing") {
        const decisionValue = extra.decision ?? active.decision;
        const decisionAtValue = extra.decisionAt ?? active.decisionAt;
        if (decisionValue == null) {
            return {
                ...base,
                decision: null,
                decisionStatus: overrideStatus,
                decisionMs: durationMs,
                positionStatus: "not-presented",
                positionMode: null,
                clickPoint: null,
                positionMs: null,
            };
        }
        const decisionMs = Math.max(0, decisionAtValue - active.presentedAt);
        const positionMs = Math.max(0, durationMs - decisionMs);
        const posStatus = overrideStatus === "answered" ? "answered" : overrideStatus;
        return {
            ...base,
            decision: decisionValue,
            decisionStatus: "answered",
            decisionMs,
            positionStatus: extra.positionStatus ?? posStatus,
            positionMode: extra.positionMode ?? null,
            clickPoint: extra.clickPoint ?? null,
            positionMs: extra.positionStatus === "not-applicable" ? 0 : positionMs,
        };
    }

    return {
        ...base,
        status: overrideStatus,
        choices: extra.choices ?? [],
        elapsedMs: durationMs,
    };
}

function handleTimeout() {
    window.clearInterval(state.timerId);
    const trial = currentTrial();
    if (!trial || !state.record?.active || trial.isPractice) return;
    const now = state.record.active.presentedAt + LIMIT_MS;
    const obs = buildObservation(trial, state.record.active, now, "timeout");
    const responses = [...state.record.responses, obs];
    const done = responses.length === state.trials.length;
    const stageUpdate = done ? { stage: "tlx" } : {};
    if (saveRecord({ ...state.record, ...stageUpdate, active: null, responses })) {
        if (done) showTlxScreen();
        else showTransitionScreen("時間切れとなりました（記録済み）。次の問題へ進めます。");
    }
}

function finishCurrentTrial(statusValue, extra = {}) {
    window.clearInterval(state.timerId);
    const trial = currentTrial();
    if (!trial || !state.record?.active) return;
    const now = Date.now();
    const timedOut = !trial.isPractice && now - state.record.active.presentedAt >= LIMIT_MS;
    const effStatus = timedOut ? "timeout" : statusValue;
    const effExtra = timedOut ? {} : extra;
    const obs = buildObservation(trial, state.record.active, now, effStatus, effExtra);

    if (trial.isPractice) {
        const practiceResponses = [...state.record.practiceResponses, obs];
        const feedback = createPracticeFeedback(trial, obs);
        const nextStage = practiceResponses.length >= state.practiceTrials.length ? "ready_main" : "practice";
        if (saveRecord({ ...state.record, stage: nextStage, active: null, practiceResponses })) {
            showTransitionScreen(null, feedback);
        }
        return;
    }

    const responses = [...state.record.responses, obs];
    const done = responses.length === state.trials.length;
    const stageUpdate = done ? { stage: "tlx" } : {};
    if (saveRecord({ ...state.record, ...stageUpdate, active: null, responses })) {
        if (done) showTlxScreen();
        else showTransitionScreen(null);
    }
}

function createPracticeFeedback(trial, obs) {
    if (trial.task === "sharing") {
        const truth = membershipTruth(trial.pair, state.data.incidence);
        const correct = obs.decision === truth;
        const geom = computePracticeFeedbackGeometry(state.data, trial, trial.condition);
        return (correct ? "正解です！" : `正答は「${truth === "shared" ? "共有する" : "共有しない"}」でした。`) +
            ` （共有頂点の有無を 2.5D の水平層ガイドと底面 XY 射影で照合できます。該当座標数=${geom.points.length}）`;
    }
    const truthIdx = tracingTruth(trial, state.data.incidence, trial.condition);
    const truthLabels = truthIdx.map((i) => CANDIDATE_STYLES[i].label).join("・");
    const picked = [...obs.choices].sort().map((i) => CANDIDATE_STYLES[i].label).join("・") || "なし";
    const exact = truthIdx.length === obs.choices.length && truthIdx.every((i) => obs.choices.includes(i));
    return (exact ? "正解です！" : `正答は候補 ${truthLabels} でした（あなたの回答: ${picked}）。`) +
        " 白抜きソケットの付いた層で柱に接する面のみを選び、ソケットの無い中間層を横切る面は除外します。";
}

function showTlxScreen() {
    $("trial-grid").hidden = true;
    $("transition-card").hidden = true;
    $("tlx-card").hidden = false;
    $("clock-label").textContent = "";
    $("clock-label").className = "clock";
    $("phase-pill").textContent = "負荷アンケート";
    $("phase-pill").className = "phase-pill main";
    $("progress-label").textContent = "24 / 24 問回答済み — NASA-TLX";
    $("view-mode-label").textContent = "";
    $("tlx-input-mental")?.focus();
}

function showTransitionScreen(customNotice = null, practiceFeedback = null) {
    $("trial-grid").hidden = true;
    $("tlx-card").hidden = true;
    $("transition-card").hidden = false;
    $("clock-label").textContent = "";
    $("clock-label").className = "clock";

    const feedbackBox = $("practice-feedback-box");
    if (practiceFeedback) {
        feedbackBox.textContent = practiceFeedback;
        feedbackBox.hidden = false;
    } else {
        feedbackBox.hidden = true;
    }

    const rec = state.record;
    const nextBtn = $("next-btn");
    const dlBtn = $("complete-download-btn");
    const newBtn = $("new-session-btn");
    dlBtn.hidden = true;
    newBtn.hidden = true;
    nextBtn.hidden = false;

    if (rec.stage === "practice") {
        $("phase-pill").textContent = "練習";
        $("phase-pill").className = "phase-pill practice";
        $("progress-label").textContent = `練習 ${rec.practiceResponses.length} / ${state.practiceTrials.length} 完了`;
        $("transition-title").textContent = "練習 1 完了 — 次は追跡課題の練習です";
        $("transition-body").textContent = "次は紫色の柱と白抜き接触ソケットを使う追跡課題の練習です。準備ができたら進んでください。";
        nextBtn.textContent = "練習 2 を表示";
        nextBtn.focus();
        return;
    }

    if (rec.stage === "ready_main") {
        $("phase-pill").textContent = "練習完了";
        $("phase-pill").className = "phase-pill practice";
        $("progress-label").textContent = "本番開始前";
        $("transition-title").textContent = "練習が完了しました — 本番課題へ";
        $("transition-body").textContent = "これから本番 24 問（共有判定 16 問 ＋ 追跡 8 問）が始まります。本番では各問題に 60 秒の制限時間があります。";
        nextBtn.textContent = "本番課題を開始する";
        nextBtn.focus();
        return;
    }

    if (rec.stage === "tlx") {
        showTlxScreen();
        return;
    }

    if (rec.stage === "complete") {
        $("phase-pill").textContent = "完了";
        $("phase-pill").className = "phase-pill main";
        $("progress-label").textContent = `${rec.responses.length} / ${state.trials.length} 問完了`;
        $("view-mode-label").textContent = "";
        $("transition-title").textContent = "すべての課題とアンケートが完了しました";
        $("transition-body").textContent = "ご協力ありがとうございました。下のボタンから回答ログ JSON（NASA-TLX 含む）をダウンロードして保存してください。";
        nextBtn.hidden = true;
        dlBtn.hidden = false;
        newBtn.hidden = false;
        dlBtn.focus();
        return;
    }

    $("phase-pill").textContent = "本番";
    $("phase-pill").className = "phase-pill main";
    $("progress-label").textContent = `${rec.responses.length} / ${state.trials.length} 問を記録済み`;
    $("view-mode-label").textContent = "";
    const isTaskSwitch = rec.responses.length === 16;
    $("transition-title").textContent = isTaskSwitch ? "共有判定（16問）が完了しました" : "回答を記録しました";
    $("transition-body").textContent = customNotice ?? (isTaskSwitch
        ? "次は「柱・起点からの追跡（8問）」です。紫の白抜きソケットに接続する面を A〜D から選んでください。"
        : "準備ができたら次の問題を表示してください。タイマーは問題表示と同時に開始します。");
    nextBtn.textContent = "次の問題を表示";
    nextBtn.focus();
}

function setPickedPoint(x, y) {
    if (!state.record?.active || activeSubPhase(currentTrial()) !== "position") return;
    const clampedX = Math.round(Math.min(SVG_WIDTH, Math.max(0, x)) * 100) / 100;
    const clampedY = Math.round(Math.min(SVG_HEIGHT, Math.max(0, y)) * 100) / 100;
    state.pickedPoint = [clampedX, clampedY];

    $("picked-point")?.remove();
    const mark = document.createElementNS(svg.namespaceURI, "g");
    mark.id = "picked-point";
    mark.setAttribute("pointer-events", "none");
    mark.setAttribute("transform", `translate(${clampedX} ${clampedY})`);
    const ring = document.createElementNS(svg.namespaceURI, "circle");
    ring.setAttribute("r", "7");
    ring.setAttribute("fill", "none");
    ring.setAttribute("stroke", "#111827");
    ring.setAttribute("stroke-width", "2.2");
    const cross = document.createElementNS(svg.namespaceURI, "path");
    cross.setAttribute("d", "M-9 0H9 M0 -9V9");
    cross.setAttribute("stroke", "#dc2626");
    cross.setAttribute("stroke-width", "2");
    mark.append(ring, cross);
    svg.append(mark);

    const ptRadio = $("position-point");
    ptRadio.disabled = false;
    ptRadio.checked = true;
    $("position-point-label").textContent = `図上の位置 (${clampedX.toFixed(1)}, ${clampedY.toFixed(1)})`;
}

svg.addEventListener("click", (event) => {
    const matrix = svg.getScreenCTM();
    if (!matrix) return;
    const pt = new DOMPoint(event.clientX, event.clientY).matrixTransform(matrix.inverse());
    setPickedPoint(pt.x, pt.y);
});

svg.addEventListener("keydown", (event) => {
    const dirs = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, -1], ArrowDown: [0, 1] }[event.key];
    if (!dirs) return;
    event.preventDefault();
    const [bx, by] = state.pickedPoint ?? [SVG_WIDTH / 2, SVG_HEIGHT / 2];
    const step = event.shiftKey ? 12 : 3;
    setPickedPoint(bx + dirs[0] * step, by + dirs[1] * step);
});

$("participant-input").addEventListener("input", updateResumeNotice);

$("enrol-form").addEventListener("submit", (event) => {
    event.preventDefault();
    if (!state.bundle) return;
    const participantId = $("participant-input").value.trim();
    if (!participantId) {
        setStatus("参加者 ID を入力してください。");
        return;
    }
    const groupSelect = $("group-select").value;
    const requestedGroup = groupSelect === "auto" ? groupFromParticipantId(participantId) : Number(groupSelect);
    const key = resolveStorageKey(state.bundle.dataset, participantId);
    const storedRaw = localStorage.getItem(key);

    let initial;
    if (storedRaw) {
        try {
            const parsed = JSON.parse(storedRaw);
            if (parsed.schema === 4 && parsed.itemsSha256 === state.itemsSha256 && parsed.datasetSha256 === state.datasetSha256) {
                initial = parsed;
            }
        } catch {
            initial = null;
        }
    }
    if (!initial) {
        initial = {
            schema: 4,
            dataset: state.bundle.dataset,
            datasetSha256: state.datasetSha256,
            itemsSha256: state.itemsSha256,
            participantId,
            group: requestedGroup,
            consentedAt: new Date().toISOString(),
            startedAt: new Date().toISOString(),
            azimuthDeg: AZIMUTH_DEG,
            elevationDeg: ELEVATION_DEG,
            svgUnits: [SVG_WIDTH, SVG_HEIGHT],
            limitMs: LIMIT_MS,
            positionTolerancePx: POSITION_TOLERANCE_PX,
            stage: "practice",
            practiceResponses: [],
            responses: [],
            nasaTlx: null,
            active: null,
        };
    }

    state.storageKey = key;
    state.serialized = storedRaw;
    state.trials = assignTrials(state.bundle, state.data.incidence, initial.group);
    if (!saveRecord(initial)) return;

    $("setup-section").hidden = true;
    $("workspace-section").hidden = false;
    $("header-badge").hidden = false;
    $("participant-badge").textContent = `ID: ${initial.participantId}`;
    $("group-badge").textContent = `群 ${initial.group}`;
    setStatus("");

    if (initial.active) {
        const trial = currentTrial();
        if (trial) renderTrial(trial);
        else showTransitionScreen();
    } else if (initial.stage === "practice" && initial.practiceResponses.length === 0) {
        renderTrial(state.practiceTrials[0]);
    } else if (initial.stage === "tlx") {
        showTlxScreen();
    } else {
        showTransitionScreen();
    }
});

$("next-btn").addEventListener("click", () => {
    if (state.record.stage === "ready_main") {
        if (!saveRecord({ ...state.record, stage: "main", mainStartedAt: new Date().toISOString() })) return;
    }
    const trial = currentTrial();
    if (!trial) {
        showTransitionScreen();
        return;
    }
    renderTrial(trial);
});

$("decision-form").addEventListener("submit", (event) => {
    event.preventDefault();
    const trial = currentTrial();
    if (!trial || !state.record?.active || activeSubPhase(trial) !== "decision") return;
    const decision = new FormData(event.currentTarget).get("decision");
    if (!decision) return;
    const now = Date.now();
    if (!trial.isPractice && now - state.record.active.presentedAt >= LIMIT_MS) {
        handleTimeout();
        return;
    }
    if (decision === "unknown") {
        finishCurrentTrial("answered", {
            decision: "unknown",
            decisionAt: Math.max(state.record.active.presentedAt, now),
            positionStatus: "not-applicable",
            positionMode: null,
            clickPoint: null,
        });
        return;
    }
    if (saveRecord({
        ...state.record,
        active: { ...state.record.active, decision, decisionAt: Math.max(state.record.active.presentedAt, now) },
    })) {
        showControlForm("position", trial);
    }
});

$("position-form").addEventListener("change", () => {
    const showCross = $("position-point").checked;
    $("picked-point")?.setAttribute("visibility", showCross ? "visible" : "hidden");
});

$("position-form").addEventListener("submit", (event) => {
    event.preventDefault();
    const trial = currentTrial();
    if (!trial || !state.record?.active || activeSubPhase(trial) !== "position") return;
    const mode = new FormData(event.currentTarget).get("position");
    if (!mode || (mode === "point" && !state.pickedPoint)) return;
    finishCurrentTrial("answered", {
        positionStatus: "answered",
        positionMode: mode,
        clickPoint: mode === "point" ? state.pickedPoint : null,
    });
});

$("tracing-form").addEventListener("submit", (event) => {
    event.preventDefault();
    const trial = currentTrial();
    if (!trial || !state.record?.active || activeSubPhase(trial) !== "tracing") return;
    const choices = new FormData(event.currentTarget).getAll("face").map(Number);
    if (!choices.length) {
        setStatus("候補面を 1 つ以上選択するか、「不明」を押してください。");
        return;
    }
    setStatus("");
    finishCurrentTrial("answered", { choices });
});

$("tracing-unsure-btn").addEventListener("click", () => {
    setStatus("");
    finishCurrentTrial("unknown", { choices: [] });
});

$("tlx-form").addEventListener("submit", (event) => {
    event.preventDefault();
    if (!state.record || state.record.stage !== "tlx") return;
    const formData = new FormData(event.currentTarget);
    const ratings = {};
    for (const dim of NASA_TLX_DIMENSIONS) {
        ratings[dim.key] = Number(formData.get(dim.key));
    }
    const overall = computeNasaTlxScore(ratings);
    const nasaTlx = {
        ...ratings,
        overall,
        byPresentation: {
            planar_2d: Number(formData.get("planar2dLoad")),
            oblique_25d: Number(formData.get("oblique25dLoad")),
        },
        comment: String(formData.get("comment") ?? "").trim(),
        submittedAt: new Date().toISOString(),
    };
    const nowIso = new Date().toISOString();
    if (saveRecord({
        ...state.record,
        stage: "complete",
        nasaTlx,
        completedAt: nowIso,
    })) {
        showTransitionScreen();
    }
});

function exportJsonLog() {
    if (!state.record) return;
    if (localStorage.getItem(state.storageKey) !== state.serialized) {
        setStatus("別タブ更新のため書き出しを中止しました。ページを開き直してください。");
        return;
    }
    const now = Date.now();
    const observations = [...state.record.responses];
    if (state.record.active && !state.record.active.isPractice) {
        const trial = currentTrial();
        const timedOut = now - state.record.active.presentedAt >= LIMIT_MS;
        observations.push(buildObservation(trial, state.record.active, now, timedOut ? "timeout" : "interrupted"));
    }
    const payload = {
        ...state.record,
        plannedMainTrials: state.trials.length,
        observations,
        exportedAt: new Date(now).toISOString(),
    };
    const blob = new Blob([JSON.stringify(payload, null, 2) + "\n"], { type: "application/json" });
    const url = URL.createObjectURL(blob);
    const link = document.createElement("a");
    link.href = url;
    link.download = `free-xy-study-${state.record.participantId}-g${state.record.group}-${now}.json`;
    link.click();
    window.setTimeout(() => URL.revokeObjectURL(url), 15_000);
}

$("export-btn").addEventListener("click", exportJsonLog);
$("complete-download-btn").addEventListener("click", exportJsonLog);
$("new-session-btn").addEventListener("click", () => window.location.reload());

boot();
