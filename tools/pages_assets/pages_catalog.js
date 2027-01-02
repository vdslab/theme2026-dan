/* Public dataset catalog bridge for the GitHub Pages build.
 * Loaded before viewer_visnotes.js so launch() resolves ./data/catalog.json
 * strictly via relative URLs (safe under /<repo>/ subpaths).
 */
(() => {
    "use strict";

    const CATALOG_URL = "./data/catalog.json";

    const TEXT = {
        en: {
            datasetLabel: "Public Dataset",
            datasetAria: "Select a publicly releasable hypergraph dataset",
            compareVsBaseline: "Compare vs. Qu uniform",
            compareVsMethod: "Compare vs. Proposed",
            compareUnavailable: "No paired baseline for this dataset",
            compareTitle: "Open side-by-side synchronized comparison",
            infoButton: "Sources & Licenses",
            footerNote: "Publicly releasable datasets only · Runs entirely client-side in WebGL · Local JSON files stay in your browser.",
            modalTitle: "Public Dataset Sources & Licenses",
            modalNote: "Only publicly releasable datasets with verified provenance are bundled in this site. Private or unconfirmed-license datasets are excluded. Use Open Layout A/B in the header to inspect your own local JSON without uploading it.",
            thDataset: "Dataset",
            thMode: "Mode / Protocol",
            thStats: "|V| / |E| / K",
            thLicense: "License / Source",
            thSize: "Size",
            thSha: "SHA-256",
            attributionsHeading: "Dataset Attributions",
            loadingCatalog: "Loading public dataset catalog...",
            catalogError: (msg) => "Failed to load public catalog: " + msg,
            emptyCatalog: "No public datasets are listed in catalog.json.",
            customLocalOption: "Custom local JSON",
            metaStats: (n, m, k) => `${n.toLocaleString("en-US")} V · ${m.toLocaleString("en-US")} E · ${k} layers`,
            metaPairActive: "Side-by-side comparison active",
            closeModal: "Close",
        },
        ja: {
            datasetLabel: "公開データセット",
            datasetAria: "公開可能なハイパーグラフデータセットを選択",
            compareVsBaseline: "Qu 等間隔と比較",
            compareVsMethod: "提案手法と比較",
            compareUnavailable: "このデータには比較ペアがありません",
            compareTitle: "2 画面同期比較を開く",
            infoButton: "出典・ライセンス",
            footerNote: "公開可能なデータセットのみ収録 · WebGL でブラウザ内実行 · ローカル JSON は外部送信されません。",
            modalTitle: "公開データセットの出典とライセンス",
            modalNote: "本サイトには由来・ライセンスが確認済みの公開データセットのみ収録しています。非公開データおよびライセンス未確認データは除外済みです。ヘッダーの「配置 A/B を開く」からローカル JSON もアップロードせずに表示できます。",
            thDataset: "データセット",
            thMode: "手法・条件",
            thStats: "|V| / |E| / K",
            thLicense: "ライセンス・出典",
            thSize: "サイズ",
            thSha: "SHA-256",
            attributionsHeading: "データ出典一覧",
            loadingCatalog: "公開データセット一覧を読み込み中…",
            catalogError: (msg) => "公開カタログを読み込めません: " + msg,
            emptyCatalog: "catalog.json に公開データセットがありません。",
            customLocalOption: "ローカル JSON 表示中",
            metaStats: (n, m, k) => `${n.toLocaleString("ja-JP")} 頂点 · ${m.toLocaleString("ja-JP")} 辺 · ${k} 層`,
            metaPairActive: "2 画面同期比較を表示中",
            closeModal: "閉じる",
        },
    };

    const state = {
        catalog: null,
        byId: new Map(),
        byUrl: new Map(),
        activeId: "",
        compareActive: false,
        api: null,
        lang: "en",
        loadError: "",
    };

    function t() {
        return TEXT[state.lang] || TEXT.en;
    }

    function el(id) {
        return document.getElementById(id);
    }

    function safeExternalUrl(raw) {
        if (typeof raw !== "string" || !raw.trim()) return "";
        try {
            const parsed = new URL(raw);
            return parsed.protocol === "https:" || parsed.protocol === "http:" ? parsed.href : "";
        } catch {
            return "";
        }
    }

    function formatKb(bytes) {
        if (!Number.isFinite(bytes) || bytes <= 0) return "-";
        if (bytes >= 1024 * 1024) return (bytes / (1024 * 1024)).toFixed(2) + " MB";
        return Math.round(bytes / 1024).toLocaleString("en-US") + " KB";
    }

    function entryUrl(entry) {
        const rel = String(entry.file || "").replace(/^\/+/, "");
        if (!rel || rel.includes("..") || rel.includes(":")) {
            throw new Error("Invalid relative dataset path: " + rel);
        }
        return rel.startsWith("./") ? rel : "./" + rel;
    }

    function entryDisplayLabel(entry) {
        if (entry.viewer_label) return entry.viewer_label;
        const parts = [entry.family_label || entry.name || entry.id];
        if (entry.mode_label) parts.push(entry.mode_label);
        return parts.join(" · ");
    }

    function entryOptionLabel(entry) {
        const base = entry.mode_label ? `${entry.name || entry.id} — ${entry.mode_label}` : (entry.name || entry.id);
        const s = entry.stats || {};
        const statsBits = [];
        if (Number.isFinite(s.nodes)) statsBits.push(`V=${s.nodes}`);
        if (Number.isFinite(s.edges)) statsBits.push(`E=${s.edges}`);
        if (Number.isFinite(s.layers)) statsBits.push(`K=${s.layers}`);
        const domain = entry.domain ? `${entry.domain}` : "";
        const tail = [domain, statsBits.join(" ")].filter(Boolean).join(" · ");
        return tail ? `${base} (${tail})` : base;
    }

    function resolvePair(entry) {
        if (!entry) return null;
        if (entry.pair_baseline_id && state.byId.has(entry.pair_baseline_id)) {
            return {
                left: state.byId.get(entry.pair_baseline_id),
                right: entry,
                role: "method",
            };
        }
        if (entry.pair_target_id && state.byId.has(entry.pair_target_id)) {
            return {
                left: entry,
                right: state.byId.get(entry.pair_target_id),
                role: "baseline",
            };
        }
        return null;
    }

    function currentLangFromDom() {
        const docLang = document.documentElement.getAttribute("lang");
        return docLang === "ja" ? "ja" : "en";
    }

    function syncBarText() {
        const L = t();
        const label = el("pages-dataset-label");
        if (label) label.textContent = L.datasetLabel;
        const select = el("pages-dataset-select");
        if (select) select.setAttribute("aria-label", L.datasetAria);
        const infoBtn = el("pages-info-btn");
        if (infoBtn) infoBtn.textContent = L.infoButton;
        const footerBtn = el("pages-footer-info-btn");
        if (footerBtn) footerBtn.textContent = L.infoButton;
        const footerNote = el("pages-footer-note");
        if (footerNote) footerNote.textContent = L.footerNote;
        const modalTitle = el("pages-modal-title");
        if (modalTitle) modalTitle.textContent = L.modalTitle;
        const modalClose = el("pages-modal-close");
        if (modalClose) modalClose.textContent = L.closeModal;
        const modalNote = el("pages-modal-note");
        if (modalNote) modalNote.textContent = L.modalNote;
        const attrHeading = el("pages-attr-heading");
        if (attrHeading) attrHeading.textContent = L.attributionsHeading;
        updateControls();
        renderModalContent();
    }

    function updateControls() {
        const L = t();
        const select = el("pages-dataset-select");
        const meta = el("pages-dataset-meta");
        const compareBtn = el("pages-compare-btn");
        const errEl = el("pages-bar-error");
        if (errEl) {
            errEl.textContent = state.loadError;
            errEl.hidden = !state.loadError;
        }
        if (!state.catalog) return;

        const entry = state.byId.get(state.activeId) || null;
        if (select && entry) {
            select.value = entry.id;
        }
        if (meta) {
            if (state.compareActive) {
                meta.textContent = L.metaPairActive;
                meta.hidden = false;
            } else if (entry?.stats && Number.isFinite(entry.stats.nodes)) {
                const bits = [L.metaStats(entry.stats.nodes, entry.stats.edges, entry.stats.layers)];
                if (entry.protocol_badge) bits.push(entry.protocol_badge);
                meta.textContent = bits.join(" · ");
                meta.hidden = false;
            } else {
                meta.hidden = true;
            }
        }
        if (compareBtn) {
            const pair = resolvePair(entry);
            compareBtn.disabled = !pair;
            compareBtn.setAttribute("aria-pressed", String(Boolean(pair && state.compareActive)));
            if (!pair) {
                compareBtn.textContent = L.compareVsBaseline;
                compareBtn.title = L.compareUnavailable;
            } else {
                compareBtn.textContent = pair.role === "baseline"
                    ? (pair.right.compare_button_label || L.compareVsMethod)
                    : (entry.compare_button_label || L.compareVsBaseline);
                compareBtn.title = `${L.compareTitle}: ${entryDisplayLabel(pair.left)} vs. ${entryDisplayLabel(pair.right)}`;
            }
        }
    }

    function populateDropdown() {
        const select = el("pages-dataset-select");
        if (!select || !state.catalog) return;
        const entries = state.catalog.datasets || [];
        select.replaceChildren();
        if (!entries.length) {
            const opt = new Option(t().emptyCatalog, "");
            opt.disabled = true;
            select.append(opt);
            select.disabled = true;
            return;
        }

        const groups = new Map();
        for (const entry of entries) {
            const key = entry.family_label || entry.domain || "Datasets";
            if (!groups.has(key)) groups.set(key, []);
            groups.get(key).push(entry);
        }
        if (groups.size > 1) {
            for (const [groupLabel, list] of groups.entries()) {
                const og = document.createElement("optgroup");
                og.label = groupLabel;
                for (const entry of list) {
                    og.append(new Option(entryOptionLabel(entry), entry.id));
                }
                select.append(og);
            }
        } else {
            for (const entry of entries) {
                select.append(new Option(entryOptionLabel(entry), entry.id));
            }
        }
        select.disabled = false;
        if (state.activeId && state.byId.has(state.activeId)) {
            select.value = state.activeId;
        }
    }

    function renderModalContent() {
        const tbody = el("pages-modal-tbody");
        const attrList = el("pages-attr-list");
        const headRow = el("pages-modal-thead-row");
        if (!tbody || !attrList || !headRow || !state.catalog) return;
        const L = t();

        headRow.replaceChildren();
        for (const heading of [L.thDataset, L.thMode, L.thStats, L.thLicense, L.thSize, L.thSha]) {
            const th = document.createElement("th");
            th.textContent = heading;
            headRow.append(th);
        }

        tbody.replaceChildren();
        for (const entry of state.catalog.datasets || []) {
            const tr = document.createElement("tr");
            const tdName = document.createElement("td");
            const strong = document.createElement("strong");
            strong.textContent = entry.name || entry.id;
            tdName.append(strong);
            if (entry.domain) {
                const sub = document.createElement("div");
                sub.className = "muted";
                sub.textContent = entry.domain;
                tdName.append(sub);
            }

            const tdMode = document.createElement("td");
            tdMode.textContent = [entry.mode_label, entry.protocol_badge].filter(Boolean).join(" · ") || "-";

            const tdStats = document.createElement("td");
            const s = entry.stats || {};
            tdStats.textContent = Number.isFinite(s.nodes) ? `${s.nodes} / ${s.edges} / ${s.layers}` : "-";

            const tdLic = document.createElement("td");
            tdLic.textContent = [entry.source_label, entry.license].filter(Boolean).join(" · ") || "-";

            const tdSize = document.createElement("td");
            tdSize.textContent = formatKb(entry.bytes);

            const tdSha = document.createElement("td");
            const code = document.createElement("code");
            code.textContent = typeof entry.sha256 === "string" ? entry.sha256.slice(0, 12) : "-";
            tdSha.append(code);

            tr.append(tdName, tdMode, tdStats, tdLic, tdSize, tdSha);
            tbody.append(tr);
        }

        attrList.replaceChildren();
        for (const attr of state.catalog.attributions || []) {
            const li = document.createElement("li");
            const title = document.createElement("strong");
            title.textContent = attr.name || attr.id || "Source";
            li.append(title);
            if (attr.citation) {
                li.append(document.createTextNode(": " + attr.citation));
            }
            if (attr.license) {
                li.append(document.createTextNode(" [" + attr.license + "]"));
            }
            const href = safeExternalUrl(attr.url);
            if (href) {
                li.append(document.createTextNode(" "));
                const a = document.createElement("a");
                a.href = href;
                a.target = "_blank";
                a.rel = "noopener noreferrer";
                a.textContent = attr.link_label || "Reference";
                li.append(a);
            }
            attrList.append(li);
        }
    }

    function updateUrlQuery(datasetId, isCompare) {
        const next = new URLSearchParams();
        const cur = new URLSearchParams(window.location.search);
        for (const keep of ["lang", "theme", "color", "colormode", "style"]) {
            if (cur.has(keep)) next.set(keep, cur.get(keep));
        }
        if (datasetId) next.set("dataset", datasetId);
        if (isCompare) next.set("compare", "1");
        const query = next.toString();
        const nextUrl = window.location.pathname + (query ? "?" + query : "") + window.location.hash;
        window.history.replaceState(null, "", nextUrl);
    }

    async function loadCatalog() {
        const resp = await fetch(CATALOG_URL, { mode: "same-origin", redirect: "error" });
        if (!resp.ok) throw new Error(`HTTP ${resp.status} for ${CATALOG_URL}`);
        const data = await resp.json();
        if (!Array.isArray(data?.datasets)) {
            throw new Error("catalog.json must contain a datasets array.");
        }
        state.catalog = data;
        state.byId.clear();
        state.byUrl.clear();
        for (const entry of data.datasets) {
            state.byId.set(entry.id, entry);
            const url = entryUrl(entry);
            state.byUrl.set(url, entry);
            state.byUrl.set(url.replace(/^\.\//, ""), entry);
        }
        return data;
    }

    async function selectDatasetById(id, options = {}) {
        const entry = state.byId.get(id);
        if (!entry || !state.api) return false;
        state.activeId = id;
        state.compareActive = false;
        updateControls();
        const url = entryUrl(entry);
        const label = entryDisplayLabel(entry);
        const zOverride = entry.z_spacing_mode === "uniform" || entry.z_spacing_mode === "adaptive"
            ? entry.z_spacing_mode
            : null;
        await state.api.loadSingleA(url, label, { zSpacingModeOverride: zOverride });
        if (!options.skipUrlUpdate) updateUrlQuery(id, false);
        updateControls();
        return true;
    }

    async function toggleComparePair() {
        const entry = state.byId.get(state.activeId);
        const pair = resolvePair(entry);
        if (!pair || !state.api) return;
        if (state.compareActive) {
            state.compareActive = false;
            await selectDatasetById(entry.id);
            return;
        }
        state.compareActive = true;
        updateControls();
        await state.api.loadPair(
            {
                url: entryUrl(pair.left),
                label: entryDisplayLabel(pair.left),
                zSpacingModeOverride: pair.left.z_spacing_mode === "uniform" || pair.left.z_spacing_mode === "adaptive"
                    ? pair.left.z_spacing_mode
                    : "uniform",
            },
            {
                url: entryUrl(pair.right),
                label: entryDisplayLabel(pair.right),
                zSpacingModeOverride: pair.right.z_spacing_mode === "uniform" || pair.right.z_spacing_mode === "adaptive"
                    ? pair.right.z_spacing_mode
                    : "adaptive",
            },
        );
        updateUrlQuery(state.activeId, true);
        updateControls();
    }

    function openModal() {
        const modal = el("pages-info-modal");
        if (!modal) return;
        if (typeof modal.showModal === "function") modal.showModal();
        else modal.setAttribute("open", "");
    }

    function closeModal() {
        const modal = el("pages-info-modal");
        if (!modal) return;
        if (typeof modal.close === "function" && modal.open) modal.close();
        else modal.removeAttribute("open");
    }

    function wireUi() {
        const select = el("pages-dataset-select");
        if (select) {
            select.addEventListener("change", () => {
                if (select.value) selectDatasetById(select.value);
            });
        }
        const compareBtn = el("pages-compare-btn");
        if (compareBtn) {
            compareBtn.addEventListener("click", () => { toggleComparePair(); });
        }
        const infoBtn = el("pages-info-btn");
        if (infoBtn) infoBtn.addEventListener("click", openModal);
        const footerInfoBtn = el("pages-footer-info-btn");
        if (footerInfoBtn) footerInfoBtn.addEventListener("click", openModal);
        const modalClose = el("pages-modal-close");
        if (modalClose) modalClose.addEventListener("click", closeModal);
        const modal = el("pages-info-modal");
        if (modal) {
            modal.addEventListener("click", (evt) => {
                if (evt.target === modal) closeModal();
            });
        }
        const closeB = el("remove-b");
        if (closeB) {
            closeB.addEventListener("click", () => {
                state.compareActive = false;
                updateControls();
                if (state.activeId) updateUrlQuery(state.activeId, false);
            });
        }
        const langSelect = el("lang-mode");
        if (langSelect) {
            langSelect.addEventListener("change", () => {
                state.lang = langSelect.value === "ja" ? "ja" : "en";
                syncBarText();
            });
        }
        for (const inputId of ["file-a", "file-b"]) {
            const fileInput = el(inputId);
            if (!fileInput) continue;
            fileInput.addEventListener("change", () => {
                if (fileInput.files && fileInput.files.length > 0) {
                    if (inputId === "file-a") state.compareActive = false;
                    const meta = el("pages-dataset-meta");
                    if (meta) {
                        meta.textContent = t().customLocalOption;
                        meta.hidden = false;
                    }
                    const compareBtn = el("pages-compare-btn");
                    if (compareBtn && inputId === "file-a") {
                        compareBtn.setAttribute("aria-pressed", "false");
                    }
                }
            }, { capture: true });
        }
    }

    globalThis.__PAGES_CATALOG_READY__ = false;

    globalThis.__PAGES_VIEWER_BRIDGE__ = {
        async resolveInitial(params) {
            state.lang = params.get("lang") === "ja" ? "ja" : currentLangFromDom();
            wireUi();
            syncBarText();
            try {
                await loadCatalog();
            } catch (err) {
                state.loadError = t().catalogError(err?.message || String(err));
                updateControls();
                return null;
            }
            populateDropdown();
            renderModalContent();

            const explicitA = params.get("a");
            const explicitB = params.get("b");
            if (explicitA) {
                const matchA = state.byUrl.get(explicitA) || state.byUrl.get("./" + explicitA.replace(/^\.\//, ""));
                if (matchA) state.activeId = matchA.id;
                state.compareActive = Boolean(explicitB);
                updateControls();
                return null;
            }

            const entries = state.catalog.datasets || [];
            if (!entries.length) {
                state.loadError = t().emptyCatalog;
                updateControls();
                return null;
            }

            const requestedId = params.get("dataset");
            const defaultId = state.catalog.default_dataset_id;
            const entry = (requestedId && state.byId.get(requestedId))
                || (defaultId && state.byId.get(defaultId))
                || entries[0];
            state.activeId = entry.id;

            const wantCompare = params.get("compare") === "1";
            const pair = wantCompare ? resolvePair(entry) : null;
            if (pair) {
                state.compareActive = true;
                updateControls();
                return {
                    urlA: entryUrl(pair.left),
                    labelA: entryDisplayLabel(pair.left),
                    zSpacingA: pair.left.z_spacing_mode || "uniform",
                    urlB: entryUrl(pair.right),
                    labelB: entryDisplayLabel(pair.right),
                    zSpacingB: pair.right.z_spacing_mode || "adaptive",
                };
            }
            state.compareActive = false;
            updateControls();
            return {
                urlA: entryUrl(entry),
                labelA: entryDisplayLabel(entry),
                zSpacingA: entry.z_spacing_mode || null,
            };
        },

        attach(api) {
            state.api = api;
            state.lang = api.getLang ? api.getLang() : currentLangFromDom();
            syncBarText();
            globalThis.__PAGES_CATALOG_READY__ = true;
            globalThis.__PAGES_CATALOG_API__ = {
                selectDatasetById,
                toggleComparePair,
                openModal,
                closeModal,
                getCatalog: () => state.catalog,
                getState: () => ({
                    activeId: state.activeId,
                    compareActive: state.compareActive,
                    loadError: state.loadError,
                    loaded: api.getLoadedInfo ? api.getLoadedInfo() : null,
                }),
            };
        },
    };
})();
