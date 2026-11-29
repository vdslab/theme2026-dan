import {prepareDataset, drawView, makeFrame} from "./polygon_trace_render.js";

const $ = id => document.getElementById(id);
const cases = {original:[[49,169],[46,49]], dblp:[[27,338],[112,235]]};
const names = {proposed:"提案配置",firstFit:"入力順 first-fit",top:"上面 2D",layers:"層別平面（提案配置）"};
const params = new URLSearchParams(location.search);
const option = (value,label) => new Option(label,value);
const state = {data:null, generation:0, max:0};

function setSelect(id, value) {
    if ([...$(id).options].some(o=>o.value===value)) $(id).value=value;
}
for (const id of ["view","against"]) {
    $(id).replaceChildren(...Object.entries(names).map(([value,label])=>option(value,label)));
}
setSelect("against","firstFit");
for (const id of ["dataset","compare","style","view","against","elevation","scope"]) {
    if (params.has(id)) setSelect(id,params.get(id));
}

function currentPair() {
    if ($("pair").value==="custom") return [Number($("edge-a").value), Number($("edge-b").value)];
    return cases[$("dataset").value][Number($("pair").value)];
}

function syncVertices() {
    const [a,b]=currentPair().map(id=>state.data.edges.get(id));
    const both=a.members.filter(v=>b.members.includes(v));
    const candidates=[...new Set([...both,...a.members,...b.members])].filter(v=>state.data.memberships.get(v).length>1);
    $("vertex").replaceChildren(option("","柱を隠す"),...candidates.map(v=>option(String(v),
        (both.includes(v)?"両面 · ":"")+"V"+v)));
    if (both.length) $("vertex").value=String(both[0]);
    $("membership-note").textContent=both.length ?
        "E"+a.id+" と E"+b.id+" の共有頂点は "+both.map(v=>"V"+v).join("、")+"。丸印は所属する層、数字はその層での所属辺数です。" :
        "E"+a.id+" と E"+b.id+" に共有頂点はありません。各面の頂点を選ぶと、その頂点が他にどの辺とつながるかを確認できます。";
}

function contactsFor(title,stops) {
    for (const [z,ids] of stops) {
        const detail=document.createElement("details");
        detail.dataset.level=String(z);
        const summary=document.createElement("summary");
        summary.textContent=(title?title+" · ":"")+"Z "+z+"（"+ids.length+"辺）";
        const item=document.createElement("p");
        item.textContent=ids.map(i=>"E"+i).join("、");
        detail.append(summary,item);
        $("contacts").append(detail);
    }
}

function render() {
    if (!state.data) return;
    const pair=currentPair();
    const isStyle=$("compare").value==="style";
    $("style-field").hidden=isStyle;
    $("against-field").hidden=isStyle;
    $("view-label").textContent=isStyle?"配置":"左の配置";
    $("custom").hidden=$("pair").value!=="custom";
    const modes=[$("view").value,isStyle?$("view").value:$("against").value];
    const styles=isStyle?["fill","outline"]:[$("style").value,$("style").value];
    const elevation=Number($("elevation").value);
    const opts={pair,focus:$("scope").value==="focus",elevation};
    const frame=makeFrame(state.data,{...opts,modes});
    const vertex=$("vertex").value===""?null:Number($("vertex").value);
    const views=modes.map((mode,i)=>{
        const slot=i?"b":"a", svg=$("view-"+slot), style=styles[i];
        const view=drawView(svg,state.data,{...opts,frame,vertex,representation:mode,style,
            minLayer:Number($("low").value),maxLayer:Number($("high").value)});
        $("title-"+slot).textContent=(style==="fill"?"塗り主体":"輪郭主体")+" · "+names[mode];
        Object.assign(svg.dataset,{representation:mode,style,scale:String(frame.scale),pair:pair.join(","),
            dataset:$("dataset").value, elevation:String(elevation), visibleEdges:String(view.visibleEdges)});
        return view;
    });
    $("contacts").replaceChildren();
    if (vertex!==null) {
        contactsFor(isStyle?"":"左",views[0].stops);
        if (!isStyle) contactsFor("右",views[1].stops);
    }
    $("status").className="";
    $("status").textContent=state.data.vertices.size+" 頂点・"+state.data.edges.size+" 辺"+
        "　｜　左 "+views[0].visibleEdges+" 辺、右 "+views[1].visibleEdges+" 辺を描画"+
        "　｜　面積のない辺は点または線で表示";
    $("status").dataset.ready="true";
    const url=new URL(location.href);
    for (const id of ["dataset","pair","compare","view","against","style","elevation","scope"]) url.searchParams.set(id,$(id).value);
    if ($("pair").value==="custom") {
        url.searchParams.set("a",String(pair[0]));url.searchParams.set("b",String(pair[1]));
    } else {url.searchParams.delete("a");url.searchParams.delete("b");}
    history.replaceState(null,"",url);
}

async function load() {
    const generation=++state.generation, name=$("dataset").value;
    state.data=null;
    $("status").dataset.ready="false";$("status").className="";
    $("status").textContent="データを読み込み中…";
    for (const id of ["view-a","view-b","contacts","pair","vertex","edge-a","edge-b"]) $(id).replaceChildren();
    $("membership-note").textContent="";
    $("open-three").href="viewer_visnotes.html?trace="+name;
    $("open-task").href="reading_polygon_trace.html?dataset="+name;
    try {
        const r=await fetch("results/experiments/visnotes_polygon_trace_01/"+name+".json");
        if (!r.ok) throw Error("HTTP "+r.status);
        const data=prepareDataset(await r.json());
        if (generation!==state.generation) return;
        state.data=data;
        state.max=Math.max(...[...data.edges.values()].flatMap(e=>[e.proposed,e.firstFit]));
        $("high").value=$("high").max=$("low").max=String(state.max);
        $("low").value="0";
        $("pair").replaceChildren(...cases[name].map(([a,b],i)=>option(String(i),"E"+a+" と E"+b)),option("custom","面IDを指定"));
        const nonempty=[...data.edges.values()].filter(e=>e.members.length);
        for (const id of ["edge-a","edge-b"]) $(id).replaceChildren(...nonempty.map(e=>option(String(e.id),"E"+e.id)));
        $("edge-b").selectedIndex=1;
        if (generation===1) {
            setSelect("edge-a",params.get("a"));setSelect("edge-b",params.get("b"));
            if ($("edge-a").value!==$("edge-b").value) setSelect("pair",params.get("pair"));
        }
        syncVertices();
        render();
    } catch (err) {
        if (generation!==state.generation) return;
        $("status").textContent="データを開けません。README の起動手順とデータの保存先を確認してください。 "+err.message;
        $("status").className="error";
    }
}

$("dataset").addEventListener("change",load);
for (const id of ["pair","edge-a","edge-b"]) $(id).addEventListener("change",()=>{
    if (!state.data) return;
    if ($("edge-a").value===$("edge-b").value) {
        const alternate=$(id==="edge-a"?"edge-b":"edge-a");
        alternate.selectedIndex=(alternate.selectedIndex+1)%alternate.options.length;
    }
    syncVertices();render();
});
for (const id of ["compare","view","against","elevation","scope","style","vertex"]) $(id).addEventListener("change",render);
for (const id of ["low","high"]) $(id).addEventListener("change",()=>{
    const v=Math.min(state.max,Math.max(0,Math.round($(id).valueAsNumber)||0));
    $(id).value=String(id==="low"?Math.min(v,Number($("high").value)):Math.max(v,Number($("low").value)));
    render();
});
$("restore-layers").addEventListener("click",()=>{$("low").value="0";$("high").value=String(state.max);render();});
load();
