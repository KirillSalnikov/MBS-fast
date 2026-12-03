"""Desktop launcher and first-run discovery for MBS-fast."""
import argparse
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import webbrowser

ROOT = Path(__file__).resolve().parent
BINARIES = ('mbs-fast', 'mbs_po_gpu_float_ds', 'mbs_po_gpu_float', 'mbs_po_gpu_double', 'mbs_po_mpi')


def settings_file():
    if os.name == 'nt':
        base = Path(os.environ.get('APPDATA') or Path.home() / 'AppData/Roaming')
    else:
        base = Path(os.environ.get('XDG_CONFIG_HOME') or Path.home() / '.config')
    return base / 'mbs-fast-gui' / 'desktop.json'


def executable(path):
    return bool(path) and Path(path).is_file() and os.access(path, os.X_OK)


def discover():
    explicit = os.environ.get('MBS_FAST_BINARY')
    if executable(explicit):
        return str(Path(explicit).resolve())
    for name in BINARIES:
        found = shutil.which(name)
        if found:
            return str(Path(found).resolve())
    roots = (ROOT, Path.cwd(), ROOT.parent / 'MBS-fast', Path.home() / 'MBS-fast')
    for root in roots:
        for folder in (root, root / 'bin', root / 'gpu/bin', root / 'cpu/bin'):
            for name in BINARIES:
                path = folder / (name + ('.exe' if os.name == 'nt' else ''))
                if executable(path):
                    return str(path.resolve())
    # Reuse only the executable path if a local MBS portal is already installed.
    for config in (settings_file().with_name('portal.json'), Path.home()/'.config/mbs-lan/config.json'):
        try:
            path = Path(json.loads(config.read_text(encoding='utf-8'))['paths']['geometry_binary']).expanduser()
            path = (config.parent / path).resolve()
            if executable(path):
                return str(path)
        except (OSError, ValueError, TypeError, KeyError):
            continue
    return ''


def write_json(path, data):
    path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile('w', encoding='utf-8', dir=path.parent, delete=False) as out:
        temp = Path(out.name)
        try:
            json.dump(data, out, indent=2, ensure_ascii=False)
            out.write('\n')
        except BaseException:
            out.close()
            temp.unlink(missing_ok=True)
            raise
    try:
        os.replace(temp, path)
    finally:
        temp.unlink(missing_ok=True)


def arguments(shape, length, diameter, wave, real, imag, tolerance, backend, low, high):
    values = [float(v) for v in (length, diameter, wave, real, imag, tolerance, low, high)]
    length, diameter, wave, real, imag, tolerance, low, high = values
    if not all(map(math.isfinite, values)) or min(length, diameter, wave, real, tolerance) <= 0 or imag < 0 or tolerance >= 100 or not 0 <= low < high <= 180:
        raise ValueError('Проверьте размеры, оптику, углы и допуск от 0 до 100%.')
    geometry = {'Столбик': ['1', length, diameter], 'Буллит': ['2', length, diameter],
                'Дроксталл': ['4', length], 'Буллит-розетка': ['3', length, diameter]}[shape]
    args = ['--method', 'po', '--backend', backend, '--particle', *geometry]
    if shape == 'Буллит-розетка':
        args.append('--rosette-joined')
    return list(map(str, [*args, '--wavelength-um', wave, '--ri', real, imag,
                          '--fullauto', tolerance / 100, '--fullauto-theta-range', low, high, '--close']))


def desktop():
    import tkinter as tk
    from tkinter import filedialog, messagebox, ttk

    app = tk.Tk()
    app.title('MBS-fast')
    box = ttk.Frame(app, padding=16)
    box.pack(fill='both', expand=True)
    box.columnconfigure(1, weight=1)
    cfg = {}
    path = settings_file()
    if path.exists():
        try:
            cfg = json.loads(path.read_text(encoding='utf-8'))
            if not isinstance(cfg, dict):
                raise ValueError('Неверная структура настроек')
        except (OSError, ValueError) as err:
            messagebox.showwarning('Настройки', str(err))
            cfg = {}
    binary = tk.StringVar(value=cfg.get('binary') if executable(cfg.get('binary')) else discover())
    output = tk.StringVar(value=cfg.get('output') or str(Path.home() / 'MBS-results'))

    def choose(var, folder=False):
        selected = filedialog.askdirectory() if folder else filedialog.askopenfilename()
        if selected:
            var.set(selected)
            save()

    def save():
        write_json(path, {'binary': binary.get(), 'output': output.get()})

    for i, (label, var) in enumerate([('Программа MBS-fast', binary), ('Папка результатов', output)]):
        ttk.Label(box, text=label).grid(row=i, column=0, sticky='w')
        ttk.Entry(box, textvariable=var, width=48).grid(row=i,column=1,sticky='ew',padx=6,pady=3)
        ttk.Button(box, text='Выбрать…',command=lambda v=var,f=bool(i):choose(v,f)).grid(row=i,column=2)
    fields = {}
    specs = [('Форма', ('Столбик','Буллит','Дроксталл','Буллит-розетка')), ('Вычислитель', ('cpu','cuda')),
             ('L или SCALE, мкм','10'), ('D, мкм (кроме дроксталла)','10'), ('λ, мкм','0.532'),
             ('Re(n)','1.31'), ('Im(n)','0'), ('Допуск fullauto, %','4'),
             ('Начальный θ, °','0'), ('Конечный θ, °','180')]
    for row,(label, default) in enumerate(specs, start=3):
        ttk.Label(box,text=label).grid(row=row,column=0,sticky='w')
        var = tk.StringVar(value=default[0] if isinstance(default,tuple) else default)
        fields[label]=var
        widget = ttk.Combobox(box,textvariable=var,values=default,state='readonly') if isinstance(default,tuple) else ttk.Entry(box,textvariable=var)
        widget.grid(row=row,column=1,columnspan=2,sticky='ew',padx=6,pady=2)
    status = tk.StringVar(value='Когерентная физическая оптика')
    def start():
        try:
            if not executable(binary.get()):
                raise ValueError('Выберите установленный бинарник MBS-fast.')
            if not output.get().strip():
                raise ValueError('Выберите папку результатов.')
            shape, backend, length, diameter, wave, real, imag, tolerance, low, high = (v.get() for v in fields.values())
            args=arguments(shape,length,diameter,wave,real,imag,tolerance,backend,low,high)
            parent=Path(output.get()).expanduser().resolve()
            program=str(Path(binary.get()).resolve())
            parent.mkdir(parents=True,exist_ok=True)
            save()
            folder=Path(tempfile.mkdtemp(prefix='fullauto-',dir=parent))
            with (folder/'run.log').open('wb') as log:
                proc=subprocess.Popen([program,*args,'--output',str(folder)],cwd=folder,stdout=log,stderr=subprocess.STDOUT)
            launch.configure(state='disabled')
            def poll():
                code=proc.poll()
                if code is None:
                    status.set('Считается · '+str(folder)); app.after(1200,poll)
                else:
                    status.set(('Готово' if code==0 else f'Код выхода {code}. См. run.log')+' · '+str(folder))
                    launch.configure(state='normal')
            poll()
        except (OSError,ValueError) as err:
            messagebox.showerror('Запуск',str(err))
    actions=ttk.Frame(box)
    actions.grid(row=15,column=0,columnspan=3,pady=12,sticky='w')
    launch=ttk.Button(actions,text='Запустить расчёт',command=start);launch.pack(side='left')
    ttk.Button(actions,text='Сравнить свои матрицы',command=open_viewer).pack(side='left',padx=5)
    ttk.Label(box,textvariable=status,wraplength=550).grid(row=16,column=0,columnspan=3,sticky='w')
    app.mainloop()


def open_viewer():
    webbrowser.open((ROOT/'viewer/index.html').as_uri())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--viewer',action='store_true',help='Открыть сравнение без окна запуска')
    parser.add_argument('--detect',action='store_true',help='Показать найденный бинарник')
    opts=parser.parse_args()
    if opts.detect:
        print(discover() or 'MBS-fast не найден')
    elif opts.viewer:
        open_viewer()
    else:
        desktop()
