'use strict';
const settingsForm = $('serverSettingsForm');
let configRows = null, editingHost = '', settingsRequest = 0, checkingSettings = false;

function valuesForServer() {
 const values = {};
 for (const key of Object.keys(configRows.servers[editingHost].values)) {
  const value = settingsForm.elements.namedItem(key).value.trim();
  values[key] = key === 'port' ? Number(value) : value || null;
 }
 return values;
}

function hasServerEdits() {
 return Boolean(editingHost && JSON.stringify(valuesForServer()) !== JSON.stringify(configRows.servers[editingHost].values));
}

function resetDiagnostics() {
 $('diagnosticPanel').hidden = true;
 $('diagnosticRows').replaceChildren();
 $('settingsMessage').textContent = '';
}

function updateSettingActions() {
 $('settingsHost').disabled = checkingSettings;
 $('settingFields').disabled = $('settingPaths').disabled = !editingHost || checkingSettings;
 $('testServer').disabled = !editingHost || checkingSettings;
 $('saveServer').disabled = !editingHost || checkingSettings || !hasServerEdits();
}

function clearServerSettings() {
 settingsRequest++;
 checkingSettings = false;
 configRows = null;
 editingHost = '';
 settingsForm.reset();
 settingsForm.elements.queue_service.placeholder = settingsForm.elements.output_parent.placeholder = '';
 $('settingsHost').replaceChildren();
 settingsForm.elements.jump_via.replaceChildren();
 resetDiagnostics();
 updateSettingActions();
}

function showSettingsHost(host) {
 editingHost = host;
 $('settingsHost').value = host;
 settingsForm.elements.jump_via.innerHTML = option('', 'Напрямую') +
  Object.keys(configRows.servers).filter(h => h !== host).map(h => option(h,h)).join('');
 for (const [key,value] of Object.entries(configRows.servers[host].values)) {
  settingsForm.elements.namedItem(key).value = value ?? '';
 }
 settingsForm.elements.queue_service.placeholder = configRows.queue_service;
 settingsForm.elements.output_parent.placeholder = settingsForm.elements.campaign.value.replace(/\/$/,'') + '/results';
 resetDiagnostics();
 updateSettingActions();
}

async function openServerSettings(refresh=false) {
 if (!isAdmin || checkingSettings || (configRows && !refresh)) return;
 if (refresh && hasServerEdits() && !confirm('Загрузить сохранённые значения и сбросить правки?')) return;
 const req = ++settingsRequest;
 const rows = await api('admin/servers');
 if (!isAdmin || req !== settingsRequest) return;
 configRows = rows;
 const hosts = Object.keys(rows.servers);
 $('settingsHost').innerHTML = hosts.map(h => option(h,h)).join('');
 if (!hosts.length) {
  clearServerSettings();
  $('settingsMessage').textContent = 'Чтобы подключить первый узел, запустите setup_portal.py на компьютере портала.';
  return;
 }
 showSettingsHost(editingHost || hosts[0]);
}

$('settingsHost').onchange = e => {
 if (hasServerEdits() && !confirm('Перейти к другому серверу и сбросить правки?')) {
  e.target.value = editingHost;
  return;
 }
 showSettingsHost(e.target.value);
};
settingsForm.oninput = e => {
 if (e.target === $('settingsHost')) return;
 resetDiagnostics();
 updateSettingActions();
 settingsForm.elements.output_parent.placeholder = settingsForm.elements.campaign.value.replace(/\/$/,'') + '/results';
};

async function applyServerSettings(action) {
 if (!isAdmin || !settingsForm.reportValidity() || checkingSettings) return;
 const req = ++settingsRequest;
 const host = editingHost;
 const payload = {revision:configRows.servers[host].revision, values:valuesForServer()};
 checkingSettings = true;
 resetDiagnostics();
 updateSettingActions();
 $('settingsMessage').textContent = action === 'test' ? 'Проверяем ' + host + '…' : 'Сохраняем…';
 try {
  const answer = await api('admin/servers/' + encodeURIComponent(host) + '/' + action, payload);
  if (!isAdmin || req !== settingsRequest) return;
  if (action === 'save') {
   configRows.servers[host] = answer;
   showSettingsHost(host);
   $('settingsMessage').textContent = 'Настройки ' + host + ' сохранены.';
   const parent = $('path-'+host);
   if (parent) {
    const automatic = !parent.value || parent.value === parent.placeholder;
    parent.placeholder = answer.values.output_parent || answer.values.campaign.replace(/\/$/,'')+'/results';
    if (automatic) parent.value = parent.placeholder;
   }
   invalidatePlan();
  } else {
   const rows = $('diagnosticRows');
   for (const item of answer) {
    const term = document.createElement('dt'), detail = document.createElement('dd');
    term.textContent = item.name + (item.ok ? ' · OK' : ' · Ошибка');
    detail.textContent = item.detail;
    rows.append(term,detail);
   }
   $('diagnosticPanel').hidden = false;
   $('settingsMessage').textContent = answer.every(row=>row.ok) ? 'Проверка пройдена.' : 'Обнаружена проблема.';
  }
 } catch (error) {
  if (req !== settingsRequest) return;
  if (error.status === 403) {setAdmin(false);openLogin()}
  else $('settingsMessage').textContent = error.message;
 } finally {
  if (req === settingsRequest) {checkingSettings = false;updateSettingActions()}
 }
}
$('testServer').onclick = () => applyServerSettings('test');
settingsForm.onsubmit = e => {e.preventDefault();applyServerSettings('save')};
