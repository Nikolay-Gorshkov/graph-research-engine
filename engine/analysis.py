"""Автономная карта P и Q по снимку таблицы задач."""

import json
from pathlib import Path

_REQUIRED = (
    "kind",
    "n",
    "k",
    "w",
    "l",
    "lb",
    "ub",
    "proved",
    "complete",
    "provisional",
    "classes",
    "method",
)


def _payload(file):
    import pyarrow.parquet as pq

    methods, reasons, layers = {}, {}, {}
    points = set()
    with pq.ParquetFile(file) as parquet:
        names = set(parquet.schema_arrow.names)
        missing = set(_REQUIRED) - names
        if missing:
            raise ValueError("Не хватает полей Parquet — " + ", ".join(sorted(missing)))
        cols = list(_REQUIRED) + [name for name in ("implicit", "reason") if name in names]
        for batch in parquet.iter_batches(columns=cols, batch_size=4096):
            for r in batch.to_pylist():
                if r["kind"] == "R":
                    continue
                n, k, w, l = (r[c] for c in "nkwl")
                if (
                    r["kind"] not in ("P", "Q")
                    or (r["kind"] == "P" and (w, l) != (1, 0))
                    or (r["kind"] == "Q" and (w < 2 or l < 1))
                ):
                    raise ValueError("Тип задачи не совпадает с параметрами слоя")
                key = (n, k, w, l)
                if key in points:
                    raise ValueError(f"В снимке повторяется точка {key}")
                points.add(key)
                if (
                    (r["ub"] is not None and r["lb"] > r["ub"])
                    or (r["proved"] and (r["provisional"] or r["lb"] != r["ub"]))
                    or (r["complete"] and not r["proved"])
                ):
                    raise ValueError(f"Противоречивые границы или статус в точке {key}")
                flags = (
                    int(bool(r["proved"]))
                    | 2 * bool(r["complete"])
                    | 4 * bool(r["provisional"])
                    | 8 * bool(r.get("implicit"))
                )
                m = methods.setdefault(r["method"] or "—", len(methods))
                why = reasons.setdefault(r.get("reason") or "", len(reasons))
                # Сохраняем десятичные строки без округления в JavaScript.
                number = "—" if r["classes"] is None else str(r["classes"])
                layers.setdefault((w, l), []).append([n, k, r["lb"], r["ub"], flags, number, m, why])
    return dict(
        name=file.name,
        methods=list(methods),
        reasons=list(reasons),
        layers=[[w, l, sorted(values)] for (w, l), values in sorted(layers.items())],
    )


def html_map(path, output):
    """Построить автономный HTML по локальному Parquet. Вернуть путь к результату."""
    file = Path(path).expanduser().resolve(strict=True)
    target = Path(output).expanduser().resolve()
    if not file.is_file():
        raise ValueError("Укажите локальный файл Parquet")
    if target == file or (target.exists() and target.samefile(file)):
        raise ValueError("Путь карты совпадает с исходным Parquet")
    data = json.dumps(_payload(file), ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    # Не даём содержимому поля закрыть тег данных. Подписи выводятся через textContent.
    page = _PAGE.replace("__GRE_DATA__", data.replace("<", r"\u003c"))
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(page, encoding="utf-8")
    return target


_PAGE = r"""<!doctype html>
<html lang="ru">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>Карта параметров · Graph Research Engine</title>
<style>
*{box-sizing:border-box}
:root{--ink:#15293e;--muted:#566b7a;--line:#dce4e7;--teal:#086760;--paper:white}
body{margin:0;color:var(--ink);background:#f3f6f7;font:15px/1.5 system-ui,-apple-system,sans-serif;font-variant-numeric:tabular-nums}
main{width:min(1450px,96%);margin:clamp(18px,3vw,46px) auto}
header,.filters,.summary,.line,.legend{display:flex;align-items:center;gap:14px;flex-wrap:wrap}
header{justify-content:space-between;margin-bottom:22px}
header small{font-weight:690;font-size:11px;color:var(--teal);letter-spacing:.13em;text-transform:uppercase}
h1,h2,p{margin:0}
h1{font-size:clamp(26px,3vw,35px);letter-spacing:-.04em;font-weight:690}
h2{font-size:18px;letter-spacing:-.015em}
#source{color:var(--muted);max-width:100%;overflow-wrap:anywhere;font:13px ui-monospace,monospace}
.panel{background:var(--paper);border:1px solid var(--line);border-radius:16px;padding:20px;min-width:0}
.filters{gap:16px;border-bottom:1px solid var(--line);padding-bottom:18px}
button,select{font:inherit;color:inherit;cursor:pointer}
button{border:0}
button:focus-visible,select:focus-visible{outline:3px solid #ca761a;outline-offset:2px;z-index:5}
button:disabled,select:disabled{opacity:.52;cursor:default}
.switch{display:inline-flex;gap:3px;padding:4px;background:#eef3f4;border-radius:10px}
.switch button{padding:7px 15px;border-radius:7px;background:transparent;font-size:14px;font-weight:650}
.switch [aria-pressed=true]{color:white;background:#19374a}
label{display:flex;gap:8px;align-items:center;font-size:13px;color:var(--muted);font-weight:600}
select{font-size:14px;border:1px solid #cdd9de;border-radius:8px;padding:7px 10px;min-width:68px;background:white;color:var(--ink)}
.color{margin-left:auto}
.summary{gap:22px;color:var(--muted);font-size:13px;margin-top:16px}
.summary strong{font-size:20px;font-weight:670;color:var(--ink);margin-right:5px}
.summary #unproved,.summary #partial{color:#995010}
.layout{display:grid;grid-template-columns:minmax(0,1fr) 315px;gap:14px;margin-top:14px;align-items:start}
.line{justify-content:space-between;margin-bottom:14px}
.legend{gap:10px 15px;color:var(--muted);font-size:12px}
.key{display:inline-flex;gap:6px;align-items:center}
.swatch{width:16px;height:16px;border-radius:4px;border:1px solid #0001;flex:none}
#frame{max-height:62vh;overflow:auto;position:relative;border:1px solid var(--line);border-radius:10px}
#board{display:grid;grid-template-columns:58px auto;grid-template-rows:38px auto;position:relative;min-width:100%;width:max-content}
#corner,#xs,#ys{display:grid;background:#f2f6f7;position:sticky;z-index:2;align-items:center;text-align:center;color:#455d70;font-size:13px;font-weight:630}
#corner{left:0;top:0;z-index:4;font-size:12px;border-right:1px solid var(--line);border-bottom:1px solid var(--line)}
#xs{top:0;border-bottom:1px solid var(--line)}
#ys{left:0;align-items:center;border-right:1px solid var(--line)}
#plot{position:relative;background-image:radial-gradient(circle,#c8d3d9 1.25px,transparent 1.6px)}
.tile{position:absolute;height:40px;border-radius:6px;font-weight:650;font-size:15px;display:grid;place-items:center;line-height:1}
.tile sub{position:absolute;bottom:3px;right:4px;font-size:10px;font-weight:800}
.tile:hover{filter:brightness(.93)}
.tile[aria-pressed=true]{outline:2px solid #122638;outline-offset:1px;z-index:1;box-shadow:inset 0 0 0 2px #fff}
.tile.incomplete:before,.swatch.incomplete:before{content:"";position:absolute;top:3px;left:3px;width:0;height:0;border-top:7px solid currentColor;border-right:7px solid transparent;opacity:.85}
.swatch.incomplete{position:relative;background:#d6e8ed}
.hatched{background-image:repeating-linear-gradient(130deg,transparent 0 5px,#17304728 5px 7px)}
#symbols{margin-top:16px}
.note{font-size:13px;color:var(--muted);margin-top:12px}
#detail{overflow-wrap:anywhere}
#headline{font-size:30px;font-weight:680;letter-spacing:-.04em;line-height:1.35;margin-top:12px}
#status{background:#e8f4ef;border-radius:8px;color:#175d48;padding:9px 11px;margin:12px 0;font-size:13px;font-weight:600}
#status.warn{background:#fff2dc;color:#804108}
table{width:100%;border-collapse:collapse;font-size:14px;table-layout:fixed}
td,th{padding:9px 0;border-bottom:1px solid #e8edef}
th{font-weight:450;text-align:left;width:49%;color:var(--muted)}
td{text-align:right;font-weight:600}
[hidden]{display:none!important}
@media(max-width:900px){.layout{grid-template-columns:1fr}.color{margin-left:0}#frame{max-height:46vh}}
@media(max-width:520px){main{width:94%}.panel{padding:13px}.filters{gap:10px}.switch{width:100%}.switch button{flex:1;padding:7px 5px}.summary{gap:5px 15px}.summary strong{font-size:17px}.summary span{white-space:nowrap}.color{width:100%}.color select{flex-grow:1}}
</style>
</head>
<body>
<main>
<header><div><small>Graph Research Engine · Статусы из снимка GRE. Независимая сертификация выполняется отдельно.</small><h1>Карта параметров</h1></div><div id="source"></div></header>
<div id="empty" class="panel" hidden>В снимке нет задач P или Q. Отдельные ветви R не входят в карту.</div>
<div id="app">
<section class="panel">
<div class="filters">
<div class="switch" role="group" aria-label="Этап"><button id="P">P · Колёса</button><button id="Q">Q · Цилиндры</button></div>
<label>W <select id="w" aria-label="Число колёс W"></select></label>
<label>L <select id="l" aria-label="Внешняя степень L"></select></label>
<label class="color">Цвет <select id="mode"><option value="d">Диаметр D или верхняя оценка</option><option value="gap">Разрыв границ</option></select></label>
</div>
<div class="summary" aria-live="polite">
<span><strong id="total"></strong>точек</span>
<span><strong id="proved"></strong>доказано</span>
<span><strong id="unproved"></strong>открыто</span>
<span><strong id="partial"></strong>неполных каталогов</span>
<span><strong id="conditional"></strong>условных</span>
</div>
</section>
<div class="layout">
<section class="panel">
<div class="line"><h2 id="slice"></h2><div class="legend" id="scale"></div></div>
<div id="frame" tabindex="0" aria-label="Карта N и K"><div id="board">
<div id="corner">K ↓ N →</div><div id="xs"></div><div id="ys"></div><div id="plot"></div>
</div></div>
<div class="legend" id="symbols">
<span class="key"><b>?</b>Минимум открыт</span>
<span class="key"><i class="swatch incomplete"></i>Неполный каталог</span>
<span class="key"><i class="swatch hatched"></i>Условная оценка</span>
<span class="key"><b>—</b>Нет верхней оценки</span>
<span class="key"><b>·</b>Нет строки</span>
</div>
<p class="note" id="explain"></p>
<p class="note">Показаны только значения N и K из выбранного слоя. Ветви R для отдельных колёс исключены.</p>
</section>
<aside id="detail" class="panel" aria-live="polite">
<h2 id="point"></h2><div id="headline"></div><p id="status"></p>
<table aria-label="Сведения о выбранной точке"><tbody>
<tr><th>Нижняя граница</th><td id="lb"></td></tr>
<tr><th id="upperLabel">Верхняя граница</th><td id="ub"></td></tr>
<tr><th>Разрыв</th><td id="gap"></td></tr>
<tr><th id="countLabel">Классы</th><td id="classes"></td></tr>
<tr><th>Каталог</th><td id="catalog"></td></tr>
<tr><th>Метод</th><td id="method"></td></tr>
</tbody></table>
<p class="note" id="reason"></p>
</aside>
</div></div>
</main>
<script type="application/json" id="data">__GRE_DATA__</script>
<script>
'use strict';
const $=id=>document.getElementById(id);
const db=JSON.parse($('data').textContent);
$('source').textContent=db.name;
if(!db.layers.length) {
  $('empty').hidden=false;
  $('app').hidden=true;
} else {
  const put=(id,v)=>$(id).textContent=v;
  const uniq=a=>Array.from(new Set(a)).sort((x,y)=>x-y);
  const flag=(r,b)=>Boolean(r[4]&b);
  const gap=r=>r[3]===null?null:r[3]-r[2];
  const value=r=>$('mode').value==='d'?r[3]:gap(r);
  const wheels=uniq(db.layers.map(a=>a[0]).filter(w=>w>1));
  const hasP=db.layers.some(a=>a[0]===1);
  let rows,selected,cols,levels,width,minimum,maximum,lastWindow;
  let previousW=wheels[0],previousL;
  const palette=['#d9f1e9','#b0e2d6','#78c9c4','#47acb4','#237d96','#185c80','#163b5c'];
  const color=v=>v===null?-1:maximum===minimum?2:Math.round((v-minimum)/(maximum-minimum)*6);
  function options(id,values,preferred) {
    $(id).replaceChildren(...values.map(v=>new Option(v,v)));
    if(values.includes(preferred))$(id).value=preferred;
    $(id).disabled=values.length<2;
  }
  function showPoint(i) {
    selected=i;
    const r=rows[i], [n,k,lo,hi,flags,count,m,why]=r;
    const known=flag(r,1),complete=flag(r,2),conditional=flag(r,4);
    put('point', 'N = '+n+' · K = '+k);
    put('headline',known?'D = '+lo:conditional?'D ≥ '+lo:hi===null?'D ≥ '+lo:lo+' ≤ D ≤ '+hi);
    $('status').classList.toggle('warn',!complete);
    put('status',(conditional?'Условный результат. Минимум I ещё не доказан':known?'Минимум доказан':'Минимум открыт')+
        (complete?' · Все классы учтены':' · Каталог неполный'));
    put('lb',lo);put('ub',hi??'Не найдена');
    put('upperLabel',conditional?'Условная оценка':'Верхняя граница');
    put('gap',gap(r)===null?'—':gap(r)+(conditional?' (условно)':''));
    put('countLabel',complete?'Всего классов':known?'Учтено классов':'Классы кандидатов');
    put('classes',count);
    put('catalog',(complete?'Полный':'Неполный')+(flag(r,8)?' · По номеру':''));
    put('method',db.methods[m]);put('reason',db.reasons[why]);
    document.querySelectorAll('.tile[aria-pressed=true]').forEach(x=>x.setAttribute('aria-pressed','false'));
    $('tile'+i)?.setAttribute('aria-pressed','true');
  }
  function draw() {
    const pane=$('frame'),plot=$('plot');
    const first=Math.max(0,Math.floor(pane.scrollTop/46)-3);
    const last=Math.min(levels.length,first+Math.ceil(pane.clientHeight/46)+7);
    const left=Math.max(0,Math.floor(pane.scrollLeft/width)-3);
    const right=Math.min(cols.length,left+Math.ceil(pane.clientWidth/width)+7);
    const view=[first,last,left,right].join();
    if(view===lastWindow)return;
    lastWindow=view;
    const nodes=document.createDocumentFragment();
    for(let y=first;y<last;y++){
      for(let x=left;x<right;x++){
        const i=levels[y].get(cols[x]);
        if(i===undefined)continue;
        const r=rows[i],v=value(r),c=color(v);
        const tile=document.createElement('button');
        tile.id='tile'+i;tile.className='tile';
        tile.textContent=v??'—';
        tile.style.left=(x*width+3)+'px';tile.style.top=(y*46+3)+'px';
        tile.style.width=(width-6)+'px';
        tile.style.backgroundColor=c<0?'#edf0f3':palette[c];
        tile.style.color=c>=4?'white':'#132d42';
        if(!flag(r,2))tile.classList.add('incomplete');
        if(flag(r,4))tile.classList.add('hatched');
        if(!flag(r,1)){
          const mark=document.createElement('sub');mark.textContent='?';tile.append(mark);
        }
        tile.title='N='+r[0]+', K='+r[1]+' · '+(flag(r,4)?'условно · ':'')+'['+r[2]+', '+(r[3]??'∞')+']';
        tile.setAttribute('aria-label',tile.title);tile.setAttribute('aria-pressed',String(i===selected));
        tile.onclick=()=>showPoint(i);
        nodes.append(tile);
      }
    }
    plot.replaceChildren(nodes);
  }
  function resize() {
    const pane=$('frame');
    width=Math.max(48,Math.floor((pane.clientWidth-58)/cols.length));
    const pixels=width*cols.length+'px';
    $('xs').style.gridTemplateColumns='repeat('+cols.length+','+width+'px)';
    $('ys').style.gridTemplateRows='repeat('+levels.length+',46px)';
    $('plot').style.width=pixels;$('plot').style.height=46*levels.length+'px';
    $('plot').style.backgroundSize=width+'px 46px';
    lastWindow=null;
    draw();
  }
  function refresh() {
    const w=Number($('w').value),l=Number($('l').value);
    rows=db.layers.find(a=>a[0]===w&&a[1]===l)[2];
    if(w>1){previousW=w;previousL=l}
    put('slice',w===1?'Колёса · P':'Цилиндры · W = '+w+', L = '+l);
    put('total',rows.length);
    const proved=rows.filter(r=>flag(r,1)).length;
    put('proved',proved);put('unproved',rows.length-proved);
    put('partial',rows.filter(r=>!flag(r,2)).length);
    put('conditional',rows.filter(r=>flag(r,4)).length);
    cols=uniq(rows.map(r=>r[0]));
    const ks=uniq(rows.map(r=>r[1]));
    levels=ks.map(()=>new Map());
    const idx=new Map(ks.map((k,i)=>[k,i]));
    rows.forEach((r,i)=>levels[idx.get(r[1])].set(r[0],i));
    function labels(name,items){
      $(name).replaceChildren(...items.map(v=>{const el=document.createElement('span');el.textContent=v;return el}));
    }
    labels('xs',cols);labels('ys',ks);
    selected=0;
    $('frame').scrollTo(0,0);
    recolor();showPoint(0);
  }
  function recolor() {
    const vals=uniq(rows.map(value).filter(v=>v!==null));
    minimum=vals[0];maximum=vals.at(-1);
    const keys=vals.length<=7?vals:Array.from({length:7},(_,i)=>vals[Math.round(i*(vals.length-1)/6)]);
    $('scale').replaceChildren(...keys.map(v=>{
      const el=document.createElement('span');el.className='key';
      const swatch=document.createElement('i');swatch.className='swatch';
      swatch.style.backgroundColor=palette[color(v)];el.append(swatch,String(v));return el;
    }));
    put('explain',$('mode').value==='d'?'Цвет показывает D для доказанного минимума и верхнюю оценку для открытой задачи.':
        'Разрыв равен разности верхней и нижней границ. Нулевой условный разрыв не доказывает минимум.');
    resize();
  }
  function chooseL() {
    const w=Number($('w').value);
    options('l',db.layers.filter(a=>a[0]===w).map(a=>a[1]),previousL);
    refresh();
  }
  function stage(kind) {
    for(const id of ['P','Q'])$(id).setAttribute('aria-pressed',String(kind===id));
    options('w',kind==='P'?[1]:wheels,previousW);chooseL();
  }
  $('P').disabled=!hasP;$('Q').disabled=!wheels.length;
  $('P').onclick=()=>stage('P');$('Q').onclick=()=>stage('Q');
  $('w').onchange=chooseL;$('l').onchange=refresh;$('mode').onchange=recolor;
  $('frame').onscroll=draw;
  window.addEventListener('resize',resize);
  stage(hasP?'P':'Q');
}
</script>
</body></html>"""
