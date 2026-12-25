'use strict';

const $ = id => document.getElementById(id);
const all = selector => document.querySelectorAll(selector);
const show = (element, visible) => { element.toggleAttribute('hidden', !visible); };
const text = (id, value) => { if ($(id).textContent !== String(value)) $(id).textContent = value; };
const html = (id, value) => { if ($(id).innerHTML !== value) $(id).innerHTML = value; };
const escapeHTML = value => String(value ?? '—').replace(/[&<>"']/g, c =>
  ({'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;'})[c]);
const paths = {
  panel: 'M3 3h7v7H3z M14 3h7v7h-7z M3 14h7v7H3z M14 14h7v7h-7z',
  table: 'M3 4h18v16H3z M3 9h18M3 14h18M9 9v11',
  history: 'M3 11a9 9 0 1 1 2 7M3 4v7h6M12 7v5l4 2',
  settings: 'M9 5l1-3h4l1 3 2 1 3-.5 2 3.5-2 2v2l2 2-2 3.5-3-.5-2 1-1 3h-4l-1-3-2-1-3 .5L2 15l2-2v-2L2 9l2-3.5L7 6z M16 12a4 4 0 1 1-8 0 4 4 0 0 1 8 0',
  play: 'M6 4l13 8-13 8z', pause: 'M6 4h3v16H6zM15 4h3v16h-3z', stop: 'M5 5h14v14H5z',
  clock: 'M21 12a9 9 0 1 1-18 0 9 9 0 0 1 18 0M12 7v5l3 2',
  save: 'M4 3h13l4 4v14H3V3z M8 3v6h8V3M7 21v-8h10v8',
  file: 'M5 3h9l5 5v13H5z M13 3v6h6M9 13h6M9 17h4',
  sliders: 'M3 7h3m4 0h11M3 17h11m4 0h3M10 7a2 2 0 1 1-4 0 2 2 0 1 1 4 0M18 17a2 2 0 1 1-4 0 2 2 0 1 1 4 0',
  cpu: 'M5 5h14v14H5zM9 9h6v6H9z M9 2v3M15 2v3M9 19v3M15 19v3M2 9h3M2 15h3M19 9h3M19 15h3',
  ram: 'M3 6h18v12H3z M7 10v3m5-3v3m5-3v3M3 16h18',
  threads: 'M3 3h6v6H3zM15 15h6v6h-6zM3 15h6v6H3zM6 9v6M6 12h12v3',
  storage: 'M4 6a8 3 0 1 0 16 0 8 3 0 1 0-16 0v12a8 3 0 0 0 16 0V6M4 12a8 3 0 0 0 16 0',
  disk: 'M3 13l3-9h12l3 9v7H3z M3 13h18M7 16h1M11 16h1',
  right: 'M9 5l7 7-7 7', left: 'M15 5l-7 7 7 7', down: 'M5 9l7 7 7-7',
  download: 'M12 3v12M7 10l5 5 5-5M4 15v5h16v-5',
  filter: 'M3 4h18l-7 9v6l-4 2v-8z', plus: 'M5 12h14M12 5v14',
  close: 'M5 5l14 14 M5 19 19 5', minus: 'M5 12h14',
  fit: 'M3 9V3h6M15 3h6v6M21 15v6h-6M9 21H3v-6', enter:'M20 5v9H4M10 8l-6 6 6 6'
};
const icon = name => `<svg width="18" height="18" viewBox="0 0 24 24" fill="none" stroke="currentColor"
  stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="${paths[name]}"/></svg>`;
all('[data-icon]').forEach(el => { el.outerHTML = icon(el.dataset.icon); });

// Decorative projection of two cycles. It is separate from the solution viewer.
function drawMotif() {
  let lines = '', dots = '';
  for (const y of [81, 182]) {
    const ring = Array.from({length: 12}, (_, i) =>
      [150 + 113 * Math.cos(i * Math.PI / 6), y + 50 * Math.sin(i * Math.PI / 6)]);
    lines += `<polygon points="${ring.join(' ')}" stroke="#91beff" stroke-width="1.7"/>`;
    ring.forEach(([x, v], i) => {
      const [a, b] = ring[(i + 5) % 12];
      lines += `<path d="M${x} ${v}L${a} ${b}" stroke="#6892e4" opacity="0.57"/>`;
      if (y === 81) lines += `<path d="M${x} ${v}v101" stroke="#51d7c3" opacity="0.8" stroke-width="1.4"/>`;
      dots += `<circle cx="${x}" cy="${v}" r="4" stroke="#223b62" fill="${y === 81 ? '#ceedff' : '#74ead8'}"/>`;
    });
  }
  html('motif', lines + dots);
}
drawMotif();

const statusNames = {idle:'Готов к запуску', running:'Идёт поиск', paused:'На паузе', stopping:'Остановка',
  completed:'Завершена', stopped:'Остановлена', failed:'Ошибка', interrupted:'Прервана'};
const stages = {wheel:'Колёса', cylinder:'Цилиндры', both:'Колёса и цилиндры'};
const stageName = row => row.stage === 1 ? 'I · Колесо' : 'II · Цилиндр';
const parentLabel = row => row.kind === 'R' ? 'R · Колесо №' + integer(row.ref) : '';
const methods = {exact:'Точный перебор', search:'Поиск', anneal:'Имитация отжига', local:'Локальный поиск',
  tabu:'Поиск с запретами', random:'Случайный поиск', formula:'Формула', bounds:'Границы',
  joint:'Совместный поиск', pending:'В очереди', analytic:'Аналитически', heuristic:'Эвристика',
  construct:'Конструкция', transfer:'Перенос изоморфизма'};
const method = name => {
  const [scope, engine] = String(name).split('-');
  if (engine && methods[engine]) return (scope === 'joint' ? 'Совместный · ' : '') + methods[engine];
  return escapeHTML(methods[name] || name || '—');
};
const form = $('config').elements;
const decimal = (n, digits = 0) => n == null ? '—' :
  Number(n).toLocaleString('ru-RU', {maximumFractionDigits: digits});
const integer = n => /^\d+$/.test(n) ? BigInt(n).toLocaleString('ru-RU') : '—';
const duration = s => {
  if (s == null) return 'Без лимита';
  if (s > 0 && s < 1) return Math.max(1, Math.round(s * 1000)) + ' мс';
  const t = Math.max(0, Math.floor(s));
  return [Math.floor(t / 3600), Math.floor(t / 60) % 60, t % 60].map(x => String(x).padStart(2, '0')).join(':');
};
const params = row => `N = ${row.n} · K = ${row.k}` +
  (row.stage === 1 || row.stage === 'wheel' ? '' : ` · W = ${row.w} · L = ${row.l}`);
const bounds = row => row.lb != null && row.lb === row.ub ? integer(row.lb)
  : `${integer(row.lb)} – ${row.ub == null ? '?' : integer(row.ub)}`;
const proof = row => row.proved
  ? '<span class="badge good">Доказан в GRE</span>' : '<span class="badge pending">Не доказан</span>';
const reportLink = path => {
  if (!path) return '';
  const url = new URL(path, location.origin);
  return url.origin === location.origin ? url.href : '';
};

let state, page, offset = 0, filter = '', latest = [], connected = false, busy = false;
let timer, statusRequest = 0, resultRequest = 0, toastTimer;
const pageSize = 50;
function toast(message, error = false) {
  text('toast', message);
  $('toast').classList.toggle('error', error);
  show($('toast'), true);
  clearTimeout(toastTimer);
  toastTimer = setTimeout(() => show($('toast'), false), error ? 8000 : 3500);
}
async function request(path, data) {
  let response;
  try {
    response = await fetch('/api/' + path, {cache:'no-store', signal:AbortSignal.timeout(data ? 60000 : 15000),
      ...(data && {method:'POST', headers:{'Content-Type':'application/json'}, body:JSON.stringify(data)})});
  } catch {
    throw Error('Нет ответа от локального сервера. Проверьте подключение и состояние поиска.');
  }
  const payload = await response.json().catch(() => null);
  if (!response.ok || payload?.error) throw Error(payload?.error || 'Ошибка сервера ' + response.status);
  return payload;
}
function setControls() {
  const status = state?.status;
  const running = status === 'running', paused = status === 'paused';
  const live = running || paused, stopping = status === 'stopping';
  const buttons = {pause:running, resume:paused || ['stopped', 'interrupted'].includes(status),
    save:live, stop:live, extend:live && state.remaining != null};
  all('[data-action]').forEach(button => {
    show(button, buttons[button.dataset.action]);
    button.disabled = !connected || busy;
  });
  all('[data-new]').forEach(button => {
    show(button, !live && !stopping);
    button.disabled = !connected || busy;
  });
  $('limits').disabled = $('settings').disabled = !connected || busy || stopping;
}
function renderStatus(s) {
  const idle = s.status === 'idle', c = s.config || {};
  const finished = ['failed','completed','stopped','interrupted'].includes(s.status);
  text('session', s.session ? 'Сессия №' + s.session : '');
  text('status', statusNames[s.status] || s.status);
  $('status').dataset.status = s.status;
  text('summary', idle ? 'Поиск минимального диаметра' : stages[c.stage] || 'Поиск графов');
  text('subtitle', idle ? 'Задайте параметры спицевых колёс и цилиндров, чтобы найти графы с наименьшим диаметром.' : params(c));
  show($('motif'), idle || s.status === 'completed');
  show($('timing'), !idle);
  text('time-label', finished ? 'Длительность' : 'Прошло');
  text('remaining-label', finished ? 'Обработано' : 'Осталось');
  text('speed-label', finished ? 'Доказано' : 'Кандидатов/с');
  text('elapsed', duration(s.elapsed));
  text('remaining', finished ? integer(s.delta?.processed) : duration(s.remaining));
  text('speed', finished ? integer(s.delta?.proved) : decimal(s.speed));
  show($('progress'), !finished && s.remaining != null);
  if (s.remaining != null) $('progress').value = s.elapsed / (s.elapsed + s.remaining || 1);
  const report = reportLink(s.recent?.find(item => item.id === s.session)?.report);
  show($('report'), report);
  if (report) $('report').href = report;
  text('message', s.message || '');
  $('message').classList.toggle('error', s.status === 'failed');
  show($('message'), s.message);

  text('cpu', decimal(s.cpu, 1) + ' %');
  text('ram', decimal(s.ram_gb, 2) + ' ГБ');
  text('workers', decimal(s.workers));
  text('storage', s.storage_mb >= 1024 ? decimal(s.storage_mb / 1024, 2) + ' ГБ' : decimal(s.storage_mb, 2) + ' МБ');
  text('disk', decimal(s.disk_free_gb, 1) + ' ГБ');

  const keys = ['tasks','proved','open','graphs','classes'];
  const d = s.delta || {};
  all('#totals dd').forEach((el, i) => {
    const diff = d[keys[i]];
    const delta = Number(diff) ? `<small title="Изменение за сессию">${diff > 0 ? '+' + integer(diff) : decimal(diff)}</small>` : '';
    el.innerHTML = integer(s.total[keys[i]]) + delta;
  });
  text('changes', idle ? '' : 'Улучшений за сессию · ' + decimal(d.improved));
  show($('active'), s.active.length);
  text('active-count', s.active.length);
  html('active-rows', s.active.map(r => `<tr><td>№${integer(r.id)}</td><td>${stageName(r)}</td>
    <td>${escapeHTML(params(r))}</td><td>${bounds(r)}</td><td>${method(r.method)}</td></tr>`).join(''));
  show($('history'), s.recent.length);
  show($('no-sessions'), !s.recent.length);
  html('session-rows', s.recent.map(r => {
    const url = reportLink(r.report);
    const date = new Date(r.started).toLocaleString('ru-RU');
    return `<tr><td>№${integer(r.id)}</td><td>${date}</td><td><span class="badge" data-status="${escapeHTML(r.status)}">${escapeHTML(statusNames[r.status] || r.status)}</span></td>
      <td>${duration(r.elapsed)}</td><td>${url ? `<a href="${escapeHTML(url)}" data-report class="link">${icon('file')} Отчёт</a>` : '—'}</td></tr>`;
  }).join(''));
  setControls();
}
const resultQuery = () => page === 'results' ? 'limit=' + pageSize + '&offset=' + offset + filter : 'limit=6&offset=0';
let retryResults = false;
async function refresh(force = false) {
  clearTimeout(timer);
  const id = ++statusRequest;
  const include = page !== 'sessions' &&
    (force || retryResults || !connected || ['running','stopping'].includes(state?.status));
  const listId = include ? ++resultRequest : resultRequest;
  const stale = () => id !== statusRequest || (include && listId !== resultRequest);
  try {
    const next = await request(include ? 'status?results=1&' + resultQuery() : 'status');
    if (stale()) return;
    // После внешнего изменения во время простоя заново получаем обе части вместе.
    if (!include && page !== 'sessions' && listId === resultRequest &&
        (next.status !== state?.status || next.session !== state?.session ||
         JSON.stringify(next.total) !== JSON.stringify(state?.total))) return refresh(true);
    state = next;
    connected = true;
    text('network', 'На связи');
    $('network').className = 'online connected';
    show($('offline'), false);
    renderStatus(state);
    if (include) loadResults(next.results);
  } catch (e) {
    if (stale()) return;
    connected = false;
    text('network','Нет связи');
    $('network').className = 'online lost';
    text('offline', e.message + ' Данные на странице могут быть устаревшими. Повторяем подключение…');
    show($('offline'), true);
    setControls();
  } finally {
    if (id === statusRequest) timer = setTimeout(refresh, document.hidden ? 10000 :
      connected ? Math.max(300, (state.config?.refresh || 1) * 1000) : 3000);
  }
}
function route() {
  page = ['results','sessions'].includes(location.hash.slice(1)) ? location.hash.slice(1) : 'overview';
  all('nav a').forEach(el => el.dataset.page === page ? el.setAttribute('aria-current','page') : el.removeAttribute('aria-current'));
  show($('overview'), page === 'overview');
  show($('results'), page !== 'sessions');
  show($('sessions'), page === 'sessions');
  show($('all'), page === 'overview');
  ['filters','exports','result-note'].forEach(id => show($(id), page === 'results'));
  text('results-heading', 'Результаты');
  $('results').classList.toggle('full', page === 'results');
  ++resultRequest;
  if (connected) loadResults();
  else if (statusRequest) refresh(true);
  window.scrollTo(0, 0);
}
async function loadResults(preset) {
  if (page === 'sessions') return;
  const full = page === 'results', id = ++resultRequest;
  try {
    const {rows, count} = preset ?? await request('results?' + resultQuery());
    if (id !== resultRequest) return;
    retryResults = false;
    if (full && !rows.length && offset > 0) {
      offset = Math.max(0, Math.floor((count - 1) / pageSize) * pageSize);
      return loadResults();
    }
    latest = rows;
    show($('results-scroll'), rows.length);
    show($('empty'), !rows.length);
    if (!rows.length) {
      const filtered = full && filter;
      $('empty').querySelector('strong').textContent = filtered ? 'Ничего не найдено' : 'Здесь появятся результаты поиска';
      $('empty').querySelector('p').textContent = filtered ? 'Измените параметры или сбросьте фильтры.' :
        state?.status === 'running' ? 'Поиск запущен. Таблица обновится автоматически.' : 'Запустите сессию, чтобы увидеть границы диаметра и классы графов.';
    }
    html('rows', rows.map((r, i) => `<tr data-row="${i}"><td>${integer(r.id)}</td>
      <td>${stageName(r)}${r.kind === 'R' ? '<small>' + parentLabel(r) + '</small>' : ''}${r.provisional ? '<small class="provisional">Предварительно</small>' : ''}</td>
      <td>${integer(r.n)}</td><td>${integer(r.k)}</td>
      <td>${r.stage === 1 ? '—' : integer(r.w)}</td><td>${r.stage === 1 ? '—' : integer(r.l)}</td>
      <td><b>${bounds(r)}</b></td><td>${proof(r)}</td><td>${integer(r.classes)}</td><td>${r.complete ? 'Полный по GRE' : 'Неполный'}</td>
      <td><button class="link" aria-label="Открыть задачу №${integer(r.id)}">Открыть${icon('right')}</button></td></tr>`).join(''));
    show($('pagination'), full && count > 0);
    text('page-label', `${decimal(offset + 1)}–${decimal(offset + rows.length)} из ${decimal(count)}`);
    $('prev').disabled = !offset;
    $('next').disabled = offset + pageSize >= count;
  } catch (e) {
    if (id !== resultRequest) return;
    retryResults = true;
    show($('pagination'), false);
    show($('results-scroll'), false);
    show($('empty'), true);
    $('empty').querySelector('strong').textContent = 'Не удалось получить результаты';
    $('empty').querySelector('p').textContent = e.message;
  }
}
$('filters').onsubmit = event => {
  event.preventDefault();
  offset = 0;
  filter = '';
  for (const [k,v] of new FormData($('filters'))) if (v !== '') filter += '&' + k + '=' + encodeURIComponent(v);
  loadResults();
};
$('filters').onreset = () => { filter = ''; offset = 0; loadResults(); };
$('filters').elements.ref.oninput = () => {
  if ($('filters').elements.ref.value) $('filters').elements.kind.value = 'R';
};
$('filters').elements.kind.onchange = event => {
  if (event.target.value !== 'R') $('filters').elements.ref.value = '';
  if (event.target.value) $('filters').elements.stage.value = event.target.value === 'P' ? '1' : '2';
};
$('prev').onclick = () => { offset -= pageSize; loadResults(); window.scrollTo(0, 0); };
$('next').onclick = () => { offset += pageSize; loadResults(); window.scrollTo(0, 0); };
$('rows').onclick = event => {
  const row = event.target.closest('tr');
  if (row) inspect(latest[row.dataset.row]);
};

function setVisible(input, on) {
  input.disabled = !on;
  show(input.closest('label'), on);
}
function options() {
  const wheel = form.stage.value === 'wheel';
  for (const input of [form.w, form.l]) setVisible(input, !wheel);
  setVisible(form.fixed, form.stage.value === 'cylinder');
  const until = form.duration.value === 'until', timed = form.mode.value !== 'continuous';
  setVisible(form.duration, timed);
  setVisible(form.until, timed && until);
  setVisible(form.seconds, timed && !until);
  const hints = {auto:'Система сама выберет задачи в заданных диапазонах.',
    target:'Поиск для указанных параметров и диапазонов.',
    continuous:'Без ограничения времени. Сессию можно остановить на панели.'};
  text('mode-note', hints[form.mode.value] + (timed && until ? ' Остановка по местному времени сервера.' : ''));
}
$('scope').onchange = options;
const editable = ['strategy', 'threads', 'cpu', 'ram_gb', 'storage_gb', 'min_free_gb', 'checkpoint', 'refresh'];
let updating = false, targetSession;
function openSetup(settings) {
  updating = settings && ['paused','running'].includes(state.status);
  targetSession = state.session;
  const c = state.config || {};
  $('config').reset();
  for (const key of [...editable, 'stage','n','k','w','l','mode','seed','fixed','seconds','until','engine','slice_ms','batch']) {
    if (c[key] != null && c[key] !== '') form[key].value = c[key];
  }
  if (c.until) form.duration.value = 'until';
  show($('scope'), !updating);
  $('scope').disabled = updating;
  for (const input of [form.seed,form.engine,form.batch,form.slice_ms]) setVisible(input, !updating);
  show($('engine-note'), !updating);
  $('advanced').open = settings;
  $('setup').querySelector('.error').hidden = true;
  text('setup-title', updating ? 'Настройки сессии №' + targetSession : 'Новая сессия');
  text('start', updating ? 'Применить' : 'Запустить поиск');
  text('setup-note', updating ? 'Изменения вступят в силу в текущей сессии.' :
    ['stopped','interrupted'].includes(state.status) ? 'После нового запуска предыдущую сессию нельзя будет продолжить из панели.' : '');
  options();
  $('setup').showModal();
  $('setup').querySelector('.dialog-body').scrollTop = 0;
}
$('settings').onclick = $('limits').onclick = () => openSetup(true);
all('[data-new]').forEach(button => button.onclick = () => openSetup(false));
all('[data-close]').forEach(button => button.onclick = () => button.closest('dialog').close());
$('config').addEventListener('invalid', event => {
  if (event.target.closest('details')) $('advanced').open = true;
}, true);
async function submit(path, data, message, dialog) {
  if (busy) return;
  busy = true;
  setControls();
  const error = dialog?.querySelector('.error');
  if (dialog) {
    error.hidden = true;
    dialog.querySelectorAll('button').forEach(b => b.disabled = true);
  }
  try {
    if (dialog && state.session !== targetSession) throw Error('Сессия изменилась. Закройте окно и откройте его заново.');
    await request(path, data);
    dialog?.close();
    if (path === 'start' && page !== 'overview') location.hash = 'overview';
    if (path !== 'start') toast(message);
  } catch (e) {
    if (dialog?.open) {
      error.textContent = e.message;
      error.hidden = false;
    } else toast(e.message, true);
  } finally {
    if (dialog) dialog.querySelectorAll('button').forEach(b => b.disabled = false);
    busy = false;
    setControls();
    refresh(true);
  }
}
$('config').onsubmit = event => {
  event.preventDefault();
  const data = {};
  for (const [key, val] of new FormData($('config'))) {
    if (key === 'duration' || (updating && !editable.includes(key))) continue;
    data[key] = form[key].type === 'number' ? Number(val) : val.trim().replace(/[–—−]/g, '-');
  }
  if (updating) submit('control', {action:'update', ...data}, 'Настройки применены', $('setup'));
  else submit('start', data, 'Сессия запущена', $('setup'));
};
all('[data-action]').forEach(button => button.onclick = () => {
  const action = button.dataset.action;
  if (['extend','stop'].includes(action)) {
    targetSession = state.session;
    const stop = action === 'stop';
    $('command').dataset.action = action;
    $('command').querySelector('.error').hidden = true;
    text('confirm-title', (stop ? 'Остановить сессию №' : 'Продлить сессию №') + targetSession + (stop ? '?' : ''));
    text('confirm-text', stop ? 'Результаты останутся в базе. До запуска новой сессии поиск можно будет продолжить.' : 'Время добавится к текущему лимиту.');
    text('apply', stop ? 'Остановить' : 'Продлить');
    $('apply').className = stop ? 'danger' : 'primary';
    setVisible($('command').elements.seconds, !stop);
    $('confirm').showModal();
  } else submit('control', {action}, {pause:'Запрошена пауза', resume:'Поиск продолжен', save:'Запрошено сохранение'}[action]);
});
$('command').onsubmit = event => {
  event.preventDefault();
  const action = $('command').dataset.action;
  submit('control', action === 'stop' ? {action} : {action, seconds:Number($('command').elements.seconds.value)},
    action === 'stop' ? 'Запрошена остановка' : 'Время добавлено', $('confirm'));
};
document.addEventListener('click', event => {
  if (!event.target.closest('.menu summary')) document.querySelector('.menu').open = false;
});
window.addEventListener('hashchange', route);
document.addEventListener('visibilitychange', () => { if (!document.hidden) refresh(); });
route();
refresh();

// Keep catalogue indices exact even for implicitly enumerated classes.
let task, graph, graphRequest = 0, stacked = true, selection = [], coords = [];
const canvas = $('graph'), ctx = canvas.getContext('2d');
const number = $('index-form').elements.number;
let zoom = 1, shiftX = 0, shiftY = 0, drag = null, frame, radius;
function inspect(row) {
  task = row;
  text('inspect-title', stageName(row) + ' · Задача №' + row.id + (row.kind === 'R' ? ' · ' + parentLabel(row) : ''));
  html('task-info', `<strong>${escapeHTML(params(row))}</strong><span>Границы D: ${bounds(row)}</span>${proof(row)}
    <span>Классы: ${integer(row.classes)} · ${row.complete ? 'полный каталог' : 'неполный каталог'}</span>`);
  html('task-detail', `<p>Метод: ${method(row.method)} · Время: ${duration(row.elapsed)} · Попытки: ${integer(row.attempts)}</p>` +
    (row.provisional ? '<p>Предварительный результат. Поиск исходных колёс ещё не закончен.</p>' : '') +
    (row.reason ? `<p>${escapeHTML(row.reason)}</p>` : ''));
  $('metrics').open = false;
  $('inspect').showModal();
  $('inspect').querySelector('.dialog-body').scrollTop = 0;
  ['cycle','chords','external'].forEach(id => $(id).checked = true);
  stacked = row.w <= 5;
  if (row.ub == null && !row.graphs && !Number(row.classes)) {
    show($('viewer'), false);
    show($('graph-message'), true);
    text('graph-message', 'Для этой задачи пока нет сохранённых графов.');
  } else loadGraph(0n);
}
$('inspect').onclose = () => { graphRequest++; graph = null; coords = []; };
async function loadGraph(index) {
  const id = ++graphRequest;
  text('graph-message','Загрузка графа…');
  show($('graph-message'), true);
  show($('viewer'), false);
  try {
    const next = await request(`graph?id=${task.id}&index=${index}`);
    if (id !== graphRequest) return;
    graph = next;
    selection = [];
    const pos = BigInt(graph.index), count = BigInt(graph.count);
    number.value = String(pos + 1n);
    number.style.width = Math.min(20, Math.max(5, number.value.length + 3)) + 'ch';
    number.setCustomValidity('');
    text('out-of', 'из ' + integer(count));
    $('out-of').title = 'Ключ класса в GRE1 · ' + graph.class_key;
    $('earlier').disabled = pos <= 0n;
    $('later').disabled = pos + 1n >= count;
    const url = `/api/export?id=${task.id}&index=${pos}&class_key=${graph.class_key}&format=`;
    html('graph-exports', ['json','graph6','sparse6'].map(format =>
      `<a class="button" download href="${url}${format}">${icon('download')}${format === 'json' ? 'JSON' : format}</a>`).join(''));
    show($('layout'), graph.w > 1);
    show($('witness'), graph.stats?.pair?.length === 2);
    show($('metrics'), graph.stats?.distances);
    if (graph.stats?.distances) {
      const {average, diametral, radius, distances} = graph.stats;
      text('metrics-text', 'Радиус: ' + integer(radius) + ' · Среднее расстояние: ' +
        decimal(average, 4) + ' · Диаметральных пар: ' + integer(diametral));
      const max = Math.max(...Object.values(distances));
      html('distances', Object.entries(distances).map(([d,count]) => `<div>
        <span>d = ${integer(d)}</span><progress max="${max}" value="${Number(count)}"></progress>
        <b title="Число неупорядоченных пар">${integer(count)}</b></div>`).join(''));
    }
    show($('external').closest('label'), graph.w > 1);
    const v = graph.n * graph.w, e = v + graph.chords.length * graph.w + graph.external.length;
    text('graph-info', `D = ${graph.diameter} · Вершины: ${decimal(v)} · Рёбра: ${decimal(e)} · Степень: ${graph.k + graph.l}` +
    (graph.wheel_id != null || graph.parent_id != null ? ' · Колесо №' + (graph.wheel_id ?? graph.parent_id) : ''));
    show($('graph-message'), false);
    show($('viewer'), true);
    fitGraph();
    pathHint();
  } catch (e) {
    if (id !== graphRequest) return;
    text('graph-message', 'Не удалось получить граф. ' + e.message);
    if (graph) show($('viewer'), true);
  }
}
$('earlier').onclick = () => loadGraph(BigInt(graph.index) - 1n);
$('later').onclick = () => loadGraph(BigInt(graph.index) + 1n);
number.oninput = () => number.setCustomValidity('');
$('index-form').onsubmit = event => {
  event.preventDefault();
  const index = BigInt(number.value) - 1n;
  if (index >= 0n && index < BigInt(graph.count)) loadGraph(index);
  else {
    number.setCustomValidity('Введите номер от 1 до ' + graph.count);
    number.reportValidity();
  }
};
function fitGraph() {
  zoom = 1;
  shiftX = shiftY = 0;
  text('layout', stacked ? 'Развернуть колёса' : 'Свернуть в цилиндр');
  redraw();
}
function redraw() {
  cancelAnimationFrame(frame);
  frame = requestAnimationFrame(() => { if (graph && canvas.clientWidth) drawGraph(); });
}
function positionVertices(width, height) {
  const {n, w} = graph;
  const stack = w > 1 && stacked;
  const columns = stack ? 1 : Math.max(1, Math.min(w, Math.round(Math.sqrt(w * width / height))));
  const rows = Math.ceil(w / columns);
  // Project rings separately from the graph data so navigation never renumbers vertices.
  const cellW = width / columns, cellH = height / rows;
  const rx = stack ? Math.min(width * .405, cellH * 1.25) : Math.min(cellW, cellH) * .418;
  const ry = stack ? Math.min(rx * .43, cellH * .365) : rx;
  const pitch = stack ? (height - 2 * ry - 34) / (w - 1) : cellH;
  const cx = width / 2, cy = height / 2;
  const step = Math.PI * 2 / n;
  radius = Math.max(1.3, Math.min(13, .405 * step * ry * zoom, pitch * zoom * .18));
  return Array.from({length: n * w}, (_, u) => {
    const a = Math.floor(u / n), i = u % n, angle = step * (i + (w > 1 ? .23 : 0)) - Math.PI / 2;
    const amount = Math.min(columns, w - Math.floor(a / columns) * columns);
    const x = ((a % columns) - (amount - 1) / 2) * cellW + rx * Math.cos(angle);
    const y = (Math.floor(a / columns) - (rows - 1) / 2) * pitch + ry * Math.sin(angle);
    return [cx + shiftX + zoom * x, cy + shiftY + zoom * y];
  });
}
function visitEdges(type, visit) {
  const {n, w, chords, external} = graph;
  if (type === 'external') {
    for (const [u,v] of external) visit(u,v);
  } else for (let a = 0; a < w; a++) {
    const start = a * n;
    if (type === 'cycle') {
      for (let i = 0; i < n; i++) visit(start + i, start + (i + 1) % n);
    } else for (const [u,v] of chords) visit(u + start, v + start);
  }
}
const colors = {external:'#13866c', chords:'#d97c19', cycle:'#3262cf'};
function drawGraph() {
  const width = canvas.clientWidth, height = canvas.clientHeight - 36;
  const ratio = Math.min(devicePixelRatio || 1, 3);
  canvas.width = width * ratio;
  canvas.height = (height + 36) * ratio;
  ctx.scale(ratio, ratio);
  coords = positionVertices(width - (width < 550 ? 39 : 0), height);
  const sparse = coords.length < 60;
  const highlighted = new Set(selection);
  const drawLine = (u, v) => {
    ctx.moveTo(coords[u][0], coords[u][1]);
    ctx.lineTo(coords[v][0], coords[v][1]);
  };
  ctx.lineCap = 'round';
  for (const [type,color] of Object.entries(colors)) {
    if (!$(type).checked) continue;
    ctx.strokeStyle = color;
    ctx.lineWidth = sparse ? (type === 'cycle' ? 2.5 : 1.9) : 1;
    ctx.globalAlpha = selection.length ? .18 :
      type === 'cycle' ? 1 : Math.max(.085, Math.min(.86, 4 / Math.sqrt(type === 'external' ? graph.external.length : graph.chords.length * graph.w)));
    let batch = 0;
    ctx.beginPath();
    visitEdges(type, (u,v) => {
      drawLine(u,v);
      if (++batch % 2000 === 0) { ctx.stroke(); ctx.beginPath(); }
    });
    ctx.stroke();
    if (selection.length === 1) {
      ctx.globalAlpha = 1;
      ctx.beginPath();
      visitEdges(type, (u,v) => {
        if (selection[0] !== u && selection[0] !== v) return;
        highlighted.add(u);
        highlighted.add(v);
        drawLine(u,v);
      });
      ctx.stroke();
    }
  }
  ctx.globalAlpha = 1;
  if (selection.length > 1) {
    ctx.strokeStyle = '#b92d65';
    ctx.lineWidth = 3;
    ctx.beginPath();
    for (let i = 1; i < selection.length; i++) drawLine(selection[i-1],selection[i]);
    ctx.stroke();
  }
  ctx.textAlign = 'center';
  ctx.textBaseline = 'middle';
  coords.forEach(([x,y], u) => {
    if (x < -20 || x > width + 20 || y < -20 || y > height + 56) return;
    const selected = selection.includes(u);
    const r = selected ? 13 : radius;
    const label = String(u % graph.n);
    ctx.globalAlpha = !selection.length || highlighted.has(u) ? 1 : .55;
    ctx.beginPath();
    ctx.arc(x, y, r, 0, Math.PI * 2);
    ctx.fillStyle = selected ? '#b92d65' : r < 6 ? '#234e99' : '#fff';
    ctx.fill();
    ctx.strokeStyle = selected ? '#b92d65' : '#2c568f';
    ctx.lineWidth = r > 6 ? 1.7 : .7;
    ctx.stroke();
    if (r >= 7) {
      ctx.fillStyle = selected ? '#fff' : '#152e53';
      ctx.font = '600 ' + Math.min(label.length > 2 ? 10 : 12, Math.round(r * 1.25)) + 'px system-ui';
      ctx.fillText(label, x, y + .5);
    }
  });
  ctx.globalAlpha = 1;
}
function changeZoom(factor, x = 0, y = 0) {
  const next = Math.min(96, Math.max(.45, zoom * factor));
  shiftX = x + (shiftX - x) * next / zoom;
  shiftY = y + (shiftY - y) * next / zoom;
  zoom = next;
  redraw();
}
$('zoom-in').onclick = () => changeZoom(1.25);
$('zoom-out').onclick = () => changeZoom(.8);
$('fit').onclick = fitGraph;
$('layout').onclick = () => { stacked = !stacked; fitGraph(); pathHint(); };
$('witness').onclick = () => {
  selection = shortestPath(...graph.stats.pair);
  pathHint();
  fitGraph();
};
all('.legend input').forEach(el => el.onchange = redraw);
new ResizeObserver(redraw).observe(canvas);
canvas.addEventListener('wheel', event => {
  event.preventDefault();
  changeZoom(Math.exp(-event.deltaY * .002), event.offsetX - canvas.clientWidth / 2,
    event.offsetY - (canvas.clientHeight - 36) / 2);
}, {passive:false});
canvas.onpointerdown = event => {
  if (event.button !== 0 || !event.isPrimary) return;
  canvas.setPointerCapture(event.pointerId);
  drag = {x:event.clientX, y:event.clientY, dx:shiftX, dy:shiftY};
};
canvas.onpointermove = event => {
  if (!drag || !event.isPrimary) return;
  shiftX = drag.dx + event.clientX - drag.x;
  shiftY = drag.dy + event.clientY - drag.y;
  redraw();
};
canvas.onpointercancel = () => drag = null;
canvas.onpointerup = event => {
  if (!drag || !event.isPrimary || !graph) return;
  const clicked = Math.hypot(event.clientX - drag.x, event.clientY - drag.y) <= 5;
  drag = null;
  if (!clicked) return;
  let nearest = -1, distance = Math.max(10, radius + 4);
  coords.forEach(([x,y], u) => {
    const d = Math.hypot(x - event.offsetX, y - event.offsetY);
    if (d < distance) { nearest = u; distance = d; }
  });
  if (nearest < 0 || (selection.length === 1 && selection[0] === nearest)) selection = [];
  else selection = selection.length === 1 ? shortestPath(selection[0],nearest) : [nearest];
  pathHint();
  redraw();
};

// Distances always refer to the full graph, including temporarily hidden layers.
function shortestPath(source, target) {
  const size = graph.n * graph.w;
  const degree = graph.k + graph.l;
  const adj = new Uint32Array(size * degree), cursor = new Uint32Array(size);
  const add = (u,v) => { adj[degree*u + cursor[u]++] = v; adj[degree*v + cursor[v]++] = u; };
  for (const type of Object.keys(colors)) visitEdges(type, add);
  const queue = [source], parent = new Int32Array(size).fill(-1);
  parent[source] = source;
  for (let i = 0; i < queue.length; i++) {
    const u = queue[i];
    for (let j = degree*u; j < degree*(u+1); j++) {
      const v = adj[j];
      if (parent[v] !== -1) continue;
      parent[v] = u;
      if (v === target) {
        const path = [v];
        for (let p = u; p !== source; p = parent[p]) path.push(p);
        return path.concat(source).reverse();
      }
      queue.push(v);
    }
  }
  return [];
}
function pathHint() {
  const label = u => graph.w === 1 ? u : `(${Math.floor(u/graph.n)}, ${u % graph.n})`;
  text('path', !selection.length ? 'Выберите две вершины для поиска кратчайшего пути.' +
    (graph.w > 1 ? (stacked ? ' Колёса пронумерованы с 0 сверху вниз.' : ' Колёса пронумерованы с 0 по строкам слева направо.') : '') :
    selection.length === 1 ? 'Вершина ' + label(selection[0]) + '. Выберите вторую вершину.' :
    'Расстояние в полном графе: ' + (selection.length - 1) + '. Путь: ' + selection.map(label).join(' → '));
}

// A report is an immutable snapshot. Its bounds may differ from today's catalogue.
document.addEventListener('click', async event => {
  const link = event.target.closest('[data-report]');
  if (!link || !link.href.endsWith('.md') || event.metaKey || event.ctrlKey) return;
  event.preventDefault();
  const url = link.href.slice(0, -3) + '.json';
  $('report-md').href = link.href;
  $('report-json').href = url;
  text('report-title', 'Отчёт о сессии');
  text('report-body', 'Загрузка отчёта…');
  $('summary-dialog').showModal();
  try {
    const response = await fetch(url, {cache:'no-store', signal:AbortSignal.timeout(15000)});
    if (!response.ok) throw Error();
    const r = await response.json();
    if ($('report-json').href !== url) return;
    text('report-title', 'Отчёт о сессии №' + r.id);
    const labels = {processed:'Обработано задач', tasks:'Новые задачи', proved:'Минимум доказан',
      upper:'Снижена верхняя граница', lower:'Повышена нижняя граница', complete:'Полные каталоги',
      graphs:'Новые графы', classes:'Новые классы по родителям'};
    const totals = Object.entries(labels).map(([key,title]) =>
      `<div><dt>${title}</dt><dd>${integer(r.delta[key])}</dd></div>`).join('');
    const list = (title, rows) => !rows?.length ? '' : `<h3>${title}</h3>
      <div class="scroll"><table><thead><tr><th>Задача</th><th>Параметры</th><th>Границы D</th>
      <th>Классы</th><th>Минимум</th></tr></thead><tbody>${rows.map(t =>
        `<tr><td>№${integer(t.id)} · ${escapeHTML(t.kind)}${t.kind === 'R' ? ' (№' + integer(t.ref) + ')' : ''}</td>
        <td>${escapeHTML(params({...t, stage:t.w === 1 ? 1 : 2}))}</td><td>${bounds(t)}</td>
        <td>${integer(t.classes)}</td><td>${t.provisional ? 'Предварительно' : proof(t)}</td></tr>`
      ).join('')}</tbody></table></div>`;
    html('report-body', `<p><b>${escapeHTML(statusNames[r.status] || r.status)}</b> · ${new Date(r.started).toLocaleString('ru-RU')} · ${duration(r.elapsed)}</p>
      <p class="note">${escapeHTML(r.message)}</p>
      <p>${escapeHTML(stages[r.config.stage])} · ${escapeHTML(params(r.config))}</p>
      <dl>${totals}</dl>${list('Основные результаты',r.highlights)}${list('Открытые интервалы',r.open)}
      <p class="note">Показано до 20 результатов и до 30 открытых интервалов на момент завершения сессии.</p>`);
    $('report-body').scrollTop = 0;
  } catch {
    text('report-body', 'Не удалось открыть сводку. Скачайте текстовый отчёт в формате Markdown.');
  }
});
