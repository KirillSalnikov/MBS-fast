"""Validated PO fullauto settings for the multispectral campaign.

The CLI reference at the end is a snapshot of GetCliOptionSpecs and
FullAutoOptionPolicy from the mbs-joined-reserve-20261125 worktree. A flag's
presence in that reference does not grant permission to pass it to a job.
"""
from copy import deepcopy
from settings import SERVERS
import math


WAVES = [
    (0.355, 1.3243, 0), (0.4, 1.3194, 0), (0.532, 1.3116, 1.4898e-9),
    (0.85, 1.3040, 1.83e-7), (1.064, 1.3004, 1.9e-6), (1.55, 1.2906, 4.2407e-4),
]
BUDGET_HELP = (
    "Fullauto задаёт для интерполяции θ четверть общего допуска ε. При ограничении B "
    "форма передаёт ε = min(общий допуск, 4 × B), поэтому одновременно ужесточается и общий критерий. "
    "Контроллер сравнивает статистическую ошибку и остаток интерполяции в каждой строке матрицы. "
    "Число опорных углов и объём независимого пилота задаются отдельно."
)
ORIENTATION_HELP = (
    "При сравнении N и N/2 в каждом θ контроллер вычитает из ε активные резервы. "
    "Предварительный потолок C равен ε за вычетом обязательных резервов глубины и исполнения. "
    "Принятые при запуске симметрии, контроли и отсечения могут снизить его ещё. "
    "Запрошенный предел уменьшает общий ε пропорционально этому потолку."
)
NOISE_HELP = (
    "Для некогерентного сложения с локальными выборками контроллер проверяет шум разностей и "
    "изгибов по θ. Максимум относительно M11 равен ε/32, для слабых компонент требование строже. "
    "Явное значение включает локальные выборки и ограничивает общий ε величиной 32 × этот предел."
)


def field(key, label, default, help_text, **properties):
    return dict(key=key, label=label, default=default, help=help_text,
                kind=properties.pop("kind", "number"), **properties)


FIELDS = [
    field("wavelength_um", "Длина волны λ, мкм", 0.532, "Длина волны в вакууме.", min=0, step="any", exclusive_min=True),
    field("ri_real", "Действительная часть n", 1.3116, "Действительная часть показателя преломления.", min=0, step="any", exclusive_min=True),
    field("ri_imag", "Мнимая часть κ", 1.4898e-9, "Поглощение учитывается при ненулевой мнимой части.", step="any"),
    field("coherence", "Сложение пучков", "coherent", "coherent — сумма амплитуд Джонса. incoherent — сумма матриц Мюллера отдельных пучков.", kind="select", choices=["coherent", "incoherent"]),
    field("tolerance_percent", "Общий допуск, %", 4, "В процентах. Значение 4 соответствует аргументу --fullauto 0.04.", min=0, max=100, step="any", exclusive_min=True, exclusive_max=True),
    field("depth_budget_percent", "Допуск глубины, %", None, "Укажите допуск напрямую, например 1% из общих 4%.", min=0, max=60, exclusive_min=True, step="any"),
    field("angular_budget_percent", "Допуск интерполяции θ, %", None, BUDGET_HELP, min=0, max=100, step="any", exclusive_min=True, exclusive_max=True),
    field("orientation_budget_percent", "Предел изменения при удвоении ориентаций, %", None, ORIENTATION_HELP, min=0, max=100, step="any", exclusive_min=True, exclusive_max=True),
    field("angular_noise_percent", "Предел углового шума для некогерентного PO, %", None, NOISE_HELP, min=0, max=100, step="any", exclusive_min=True, exclusive_max=True),
    field("theta_min", "Начало диапазона θ, °", 0, "Первый запрошенный угол рассеяния.", min=0, max=180, step="any"),
    field("theta_max", "Конец диапазона θ, °", 180, "Последний запрошенный угол рассеяния.", min=0, max=180, step="any"),
]


def dimension(key, label, default, help_text):
    return field(key, label, default, help_text, min=0, step="any", exclusive_min=True)


DMAX = dimension("size_um", "Максимальный размер Dmax, мкм", 10, "Наибольшее расстояние между вершинами частицы.")
LENGTH = dimension("size_um", "Длина призмы L, мкм", 10, "Расстояние между основаниями призматической части.")
WIDTH = dimension("diameter_um", "Диаметр призмы D, мкм", 7, "Диаметр описанной окружности шестиугольного сечения.")
BULLET_WIDTH = dimension("diameter_um", "Диаметр призмы D, мкм", None, "Пустое поле использует ширину серии 2,31 × L⁰·⁶³, округлённую до 0,01 мкм.")
CAP = dimension("cap_um", "Высота наконечника H, мкм", None, "По умолчанию D × √3 × tan(62°) / 4.")
CAVITY = dimension("cavity_deg", "Угол полости, °", 30, "Строго меньше arctan(L/D), чтобы полости не пересекались.")
AGGREGATE_DMAX = dimension("size_um", "Максимальный размер Dmax, мкм", 1, "MBS-fast приводит встроенный агрегат к заданному расстоянию между наиболее удалёнными вершинами.")


K_EQ = dimension("k_eq", "Размер ka_eq (необязательно)", None,
                 "Если указан, программа меняет масштаб при сохранении пропорций. Итоговый r_eq = ka_eq × λ / (2π).")


def shape(value, label, help_text, *fields):
    return dict(value=value, label=label, help=help_text, fields=[*fields, K_EQ])


SHAPES = [
    shape("droxtal", "Дрокстал", "SCALE = Dmax / 2. Углы граней 32,35° и 71,81° зафиксированы программой.", DMAX),
    shape("bullet", "Пуля", "L задаёт длину призмы. Высоту наконечника программа определяет по D и углу 62°.", LENGTH, BULLET_WIDTH),
    shape("bullet_rosette_joined", "Розетка · по Dmax", "Шесть пуль с соединёнными вершинами. Для ввода L, D и H выберите розетку по размерам ветви. Длина и диаметр ветви подбираются к заданному Dmax по закону D = 2,31 × L⁰·⁶³.", DMAX),
    shape("uploaded", "Произвольная форма из файла", "Геометрия из файла MBS-fast или Wavefront OBJ. Каждый размер задаёт Dmax в микрометрах.", DMAX),
    shape("arb", "Арбитрари 1", "Геометрия arb1_planar_mbs.dat из кампании масштабируется до заданного Dmax.", DMAX),
    shape("column", "Шестигранная призма", "Встроенная частица типа 1.", LENGTH, WIDTH),
    shape("hollow", "Полый столбик", "Шестигранная призма с углублением на обоих основаниях, тип 10.", LENGTH, WIDTH, CAVITY),
    shape("rosette_custom", "Розетка по размерам ветви · L, D, H", "Шесть ветвей с общей вершиной. Размеры относятся к одной ветви. При H ≤ D/2 рёбра соседних пуль могут соприкасаться или пересекаться.", LENGTH, WIDTH, CAP),
    shape("rosette_separate", "Розетка с разнесёнными вершинами · L, D, H", "Встроенная розетка типа 3 без соединения наконечников.", LENGTH, WIDTH, CAP),
    shape("two_columns", "Агрегат из двух столбиков", "Тип 12 поддерживает ровно две одинаковые призмы.", LENGTH, WIDTH),
    shape("fixed_aggregate", "Фиксированный агрегат", "Тип 999. Масштаб SCALE задаёт Dmax.", AGGREGATE_DMAX),
]
SHAPE_BY_NAME = {item["value"]: item for item in SHAPES}

# Values inherited from multispectral_small_20261116/prepare_jobs.py. The joined
# rosette has its own verified geometry and policy in rosette_joined_release.
CAMPAIGN = {
    "fullauto-depth-search": "on", "fullauto-depth-max": 28,
    "fullauto-final-checks": "on", "fullauto-final-audit": "off",
    "fullauto-max-rounds": 512, "fullauto-cutoffs": "staged",
    "fullauto-resources": "off", "fullauto-workers": "persistent",
    "fullauto-memory-mib": 1024, "fullauto-checkpoint-seconds": 300,
    "fullauto-rotation-symmetry": "off",
}
ON_OFF = ["on", "off"]
AUTO_ON_OFF = ["auto", "on", "off"]
# key, label, allowed choices / inclusive numeric limits, native default description.
OPTIONS = [
    ("fullauto-theta-start", "Начальное число опорных θ", (2, None), "33, с учётом предела θ"),
    ("fullauto-theta-audit-count", "Ориентаций на набор в θ-пилоте", (0, None), "min(пилот, 256), ноль отключает"),
    ("max-theta-points", "Предел непосредственно вычисляемых θ", (2, None), "автоматически"),
    ("phi-points", "Фиксированное число φ", (1, None), "автоматически"),
    ("max-phi-points", "Предел числа φ", (1, 1073741820), "автоматически"),
    ("fullauto-phi-recheck", "Повторный подбор φ", ON_OFF, "on"),
    ("fullauto-audit-angular", "Угловая модель независимой проверки", AUTO_ON_OFF, "auto"),
    ("fullauto-angular-cache", "Повторное использование углов", ON_OFF, "on"),
    ("fullauto-local-orientations", "Ориентации отдельно по θ", AUTO_ON_OFF, "auto"),
    ("fullauto-initial-model", "Модель стартовой выборки", ["empirical", "xi"], "empirical"),
    ("fullauto-initial", "Стартовая выборка на набор", (1, None), "эмпирическая модель размера"),
    ("fullauto-pilot", "Обучающая выборка на набор", (1, None), "512"),
    ("fullauto-min-correction", "Минимум ориентаций на поправку", (1, None), "256"),
    ("max-orientations", "Предел ориентаций на набор", (1, None), "67108864"),
    ("fullauto-orientation-block", "Ориентаций в сохраняемом блоке", (1, None), "65536"),
    ("fullauto-incremental", "Повторное использование последовательности Соболя", ON_OFF, "on"),
    ("fullauto-max-rounds", "Предел раундов уточнения", (1, None), "32"),
    ("convergence-passes", "Последовательных успешных проходов", (1, 8), "1"),
    ("fullauto-depth-start", "Начальная глубина", (1, 27), "6"),
    ("fullauto-depth-max", "Предел глубины n", (13, 28), "18, для ряда невыпуклых форм 12"),
    ("fullauto-depth-percent", "Доля допуска, %", (0, 60), "25%"),
    ("fullauto-depth-pilot", "Ориентаций на набор в пилоте глубины", (1, None), "min(512, стартовая выборка)"),
    ("fullauto-depth-order", "Порядок подбора глубины", ["auto", "sampling-first", "depth-first"], "auto"),
    ("fullauto-depth-sharing", "Общая трассировка двух глубин", ON_OFF, "on на поддерживаемой геометрии"),
    ("fullauto-ratio-accuracy", "Проверка отношений Mij/M11", ON_OFF, "on"),
    ("fullauto-final-audit", "Независимые проверочные наборы", ON_OFF, "on при включённых итоговых проверках"),
    ("fullauto-physics-audit", "Проверка глубины и отсечений", ON_OFF, "off"),
    ("fullauto-cutoffs", "Политика отсечений", ["auto", "fast", "staged", "off"], "auto"),
    ("fullauto-analytic-controls", "Аналитические контрольные величины", AUTO_ON_OFF, "auto"),
    ("fullauto-polarization-controls", "Контроль поляризационных компонент", ON_OFF, "on"),
    ("fullauto-mirror", "Зеркальное сокращение", AUTO_ON_OFF, "auto"),
    ("fullauto-symmetry-checks", "Проверка симметрии", ON_OFF, "on"),
    ("fullauto-rotation-symmetry", "Проверка вращательной симметрии", ["auto", "off"], "auto"),
    ("fullauto-trace-backend", "Трассировка пучков", ["auto", "cpu", "resident", "hybrid", "packet-hybrid"], "auto"),
    ("fullauto-resources", "Автоподбор вычислительных ресурсов", ["auto", "off"], "auto"),
    ("fullauto-workers", "Время жизни рабочих процессов", ["auto", "persistent", "process"], "auto"),
    ("fullauto-work-queue", "Диспетчеризация блоков", AUTO_ON_OFF, "auto"),
    ("fullauto-short-packets", "Ограничение коротких пакетов θ", ["auto", "off"], "auto"),
    ("fullauto-kernel-count", "Ориентаций для настройки CUDA", (1, None), "256"),
    ("fullauto-memory-mib", "Память рабочего хранилища, МиБ", (1, None), "512 на контроллер"),
    ("fullauto-checkpoint-seconds", "Интервал контрольных точек, с", (1, None), "300"),
]
POWER_TWO = {
    "fullauto-pilot", "fullauto-initial", "fullauto-kernel-count", "fullauto-depth-pilot",
    "fullauto-theta-audit-count", "fullauto-min-correction", "fullauto-orientation-block", "max-orientations",
}
OPTION_HELP = {
    "fullauto-theta-start": "Сколько опорных углов θ взять до первого уточнения, включая концы диапазона.",
    "fullauto-theta-audit-count": "Число ориентаций на каждый независимый набор для плотной проверки сетки θ. Ноль отключает пилот.",
    "max-theta-points": "Ограничивает число непосредственно рассчитанных углов, в том числе проверочных. Выходная интерполированная таблица может быть длиннее.",
    "phi-points": "Фиксирует число азимутальных точек φ во всех пробах и в основном расчёте.",
    "max-phi-points": "Ограничивает число точек при автоматическом выборе азимутальной квадратуры.",
    "fullauto-phi-recheck": "Разрешает повторить выбор φ после плотного пилота и на углах с устойчиво высоким шумом.",
    "fullauto-audit-angular": "Проверяет угловые остатки на независимых данных с помощью модели, обученной на основном расчёте. auto учитывает ожидаемую экономию.",
    "fullauto-angular-cache": "Сохраняет рассчитанные угловые строки и использует их при добавлении новых углов θ.",
    "fullauto-local-orientations": "Разрешает выбирать объём выборки по каждому θ. on принудительно включает локальные выборки, auto учитывает их стоимость.",
    "fullauto-initial-model": "empirical оценивает стартовое N по готовым расчётам, xi использует угловой масштаб дифракции.",
    "fullauto-initial": "Задаёт начальное число ориентаций на каждый из восьми наборов основного уровня. Выборка может расти.",
    "fullauto-pilot": "Число ориентаций на набор при обучении и независимой проверке пилотных настроек.",
    "fullauto-min-correction": "Минимальная выборка на набор для поправки между уровнями глубины.",
    "max-orientations": "Максимальное N на набор для уровня и угла. Достижение предела может завершить расчёт без сходимости.",
    "fullauto-orientation-block": "Максимальный размер рабочего блока ориентаций одного набора при инкрементальном расчёте.",
    "fullauto-incremental": "При увеличении N использует уже рассчитанное начало последовательности Соболя.",
    "fullauto-max-rounds": "Останавливает уточнение после заданного числа раундов. При превышении предела результат сохраняет статус незавершённого.",
    "convergence-passes": "Требует несколько последовательных успешных проходов перед завершением.",
    "fullauto-depth-search": "Портал всегда включает автоподбор глубины FullAuto.",
    "fullauto-final-checks": "Портал всегда включает финальную проверку с увеличением глубины.",
    "fullauto-depth-start": "С какой глубины начать автоматический поиск FullAuto.",
    "fullauto-depth-max": "Портал по умолчанию ищет до n = 28. FullAuto выбирает рабочую глубину и проверяет её при n + 2.",
    "fullauto-depth-percent": "Доля фактического допуска для поиска и проверки глубины.",
    "fullauto-depth-pilot": "Начальное число парных ориентаций на набор для сравнения глубин.",
    "fullauto-depth-order": "Задаёт очередность подбора выборки и глубины. auto обычно начинает с выборки на CUDA и с глубины на CPU.",
    "fullauto-depth-sharing": "Проверяет возможность использовать одну трассировку для двух глубин выпуклой частицы.",
    "fullauto-ratio-accuracy": "Дополнительно проверяет интервалы Филлера для отношений Mij/M11 с учётом ковариации.",
    "fullauto-final-audit": "Проверяет результат по независимым наборам ориентаций. Явное on также включает итоговые проверки.",
    "fullauto-physics-audit": "Проверяет изменение при глубине n+2 и при отключении отсечений. Явное on включает итоговые проверки.",
    "fullauto-cutoffs": "Выбирает отсечения слабых пучков. staged последовательно использует сильное, умеренное и отключённое отсечение с поправками.",
    "fullauto-analytic-controls": "Использует аналитические средние по граням для снижения дисперсии. auto допускает переход к полной выборке.",
    "fullauto-polarization-controls": "Проверяет снижение дисперсии поляризационных компонент перед применением контрольных коэффициентов.",
    "fullauto-mirror": "Проверяет применимость зеркального сокращения области ориентаций. on запрашивает сокращение явно.",
    "fullauto-symmetry-checks": "Проводит пилотные проверки симметрии. В режиме off пользователь подтверждает заданные факторы симметрии самостоятельно.",
    "fullauto-rotation-symmetry": "Ищет симметрию вращения по геометрии и парным значениям матрицы. Явные факторы --symmetry имеют приоритет.",
    "fullauto-trace-backend": "Выбирает трассировку пучков на CPU, CUDA или в смешанном режиме. Дифракция при этом может выполняться на GPU.",
    "fullauto-resources": "Разрешает измерять стоимость потоков и размеры рабочих пакетов. Явно заданные ресурсы имеют приоритет.",
    "fullauto-workers": "persistent переиспользует рабочий процесс. process создаёт процесс для каждого задания.",
    "fullauto-work-queue": "Распределяет независимые углы, блоки ориентаций и уровни по общей очереди рабочих процессов.",
    "fullauto-short-packets": "Ограничивает размер подготавливаемого CUDA-пакета при небольшом числе углов θ.",
    "fullauto-kernel-count": "Число ориентаций для измерения вариантов CUDA-ядра перед основным расчётом.",
    "fullauto-memory-mib": "Предел оперативной памяти для рабочих файлов одного контроллера. Излишек помещается во временное хранилище.",
    "fullauto-checkpoint-seconds": "Интервал записи снимков рабочего состояния на диск. Для очереди по умолчанию 300 секунд.",
}


def _advanced_fields():
    options = []
    for key, label, rule, native_default in OPTIONS:
        text = f"{OPTION_HELP[key]} По умолчанию в MBS-fast — {native_default}."
        if key in POWER_TWO:
            text += " Положительные значения — степени двойки."
        if key in CAMPAIGN:
            text += f" Профиль кампании — {CAMPAIGN[key]}."
        if key == "fullauto-depth-percent":
            options.append(field(key, label, None, text, min=0, exclusive_min=True, max=60, step="any"))
        elif isinstance(rule, list):
            options.append(field(key, label, None, text, kind="select", choices=rule))
        else:
            lower, upper = rule
            options.append(field(key, label, None, text, kind="integer", min=lower,
                                 max=upper if upper is not None else 2147483646, step=1))
    return options


def parameter_schema():
    shapes=deepcopy(SHAPES)
    for shape in shapes:
        defaults={f['key']:f['default'] for f in shape['fields']}
        shape['symmetry']=_dimensions(shape['value'],defaults,'input.dat')[1]
    return deepcopy(dict(fields=FIELDS, shapes=shapes, advanced=_advanced_fields(),
                         waves=[dict(wavelength_um=w, ri_real=n, ri_imag=k) for w, n, k in WAVES],
                         flags=[v for k,v in FLAGS.items() if k != "max-reflections"], budget_help=BUDGET_HELP))


def _number(raw, key):
    if isinstance(raw, bool) or not isinstance(raw, (float, int, str)):
        raise ValueError(f"{key} — требуется число")
    try:
        value = float(raw)
    except (ValueError, OverflowError):
        raise ValueError(f"{key} — требуется конечное число") from None
    if not math.isfinite(value):
        raise ValueError(f"{key} — требуется конечное число")
    return value


def _read(raw, descriptor):
    key = descriptor["key"]
    if raw is None or raw == "":
        return descriptor["default"]
    if descriptor["kind"] == "select":
        if raw not in descriptor["choices"]:
            raise ValueError(f"{key} — допустимые значения: {', '.join(descriptor['choices'])}")
        return raw
    value = _number(raw, key)
    for bound, invalid in (("min", value < descriptor.get("min", -math.inf)),
                           ("max", value > descriptor.get("max", math.inf))):
        if invalid or (descriptor.get("exclusive_" + bound) and value == descriptor[bound]):
            raise ValueError(f"{key} — значение вне диапазона ({bound} {descriptor[bound]})")
    if descriptor["kind"] == "integer":
        if not value.is_integer():
            raise ValueError(f"{key} — требуется целое число")
        value = int(value)
        if key in POWER_TWO and value and value & (value - 1):
            raise ValueError(f"{key} — требуется степень двойки")
    return value


def _fmt(value):
    return str(int(value)) if isinstance(value, float) and value.is_integer() else str(value)


def _dimensions(name, p, geometry_file):
    args, symmetry = _shape_arguments(name, p, geometry_file)
    if p.get('k_eq') is not None:
        if '--resize-dmax-um' in args:
            args=args[:args.index('--resize-dmax-um')]
        args.extend(['--k-eq',_fmt(p['k_eq'])])
    return args,symmetry


def _shape_arguments(name, p, geometry_file):
    size = p["size_um"]
    if name in ("arb","uploaded"):
        if not geometry_file:
            raise ValueError("Для ARB требуется файл геометрии кампании")
        return ["--particle-file", str(geometry_file), "--resize-dmax-um", _fmt(size)], (1, 1)
    if name == "droxtal":
        # Legacy syntax is supported by all deployed campaign releases.
        return ["--particle", "4", "32.35", "71.81", _fmt(size / 2)], (2, 6)
    if name == "fixed_aggregate":
        return ["--particle", "999", _fmt(size)], (1, 1)
    diameter = p.get("diameter_um")
    if name == "bullet":
        if diameter is None:
            diameter = round(2.31 * size ** 0.63, 2)
            if diameter <= 0:
                raise ValueError("Для столь малой пули укажите диаметр явно")
        return ["--particle", "2", _fmt(size), _fmt(diameter)], (1, 6)
    if name == "bullet_rosette_joined":
        # Same monotone equation as multispectral_rosette_20261119/literature_geometry.py.
        lo, hi = 0.0, size / 2
        cap_factor = math.sqrt(3) / (4 * math.tan(math.radians(28)))
        for _ in range(100):
            length = (lo + hi) / 2
            diameter = 2.31 * length ** 0.63
            if 2 * math.hypot(length + cap_factor * diameter, diameter / 2) > size:
                hi = length
            else:
                lo = length
        return ["--particle", "3", _fmt(length), _fmt(diameter), "--rosette-joined"], (2, 2)
    code = {"rosette_custom": 3, "rosette_separate": 3, "column": 1, "hollow": 10, "two_columns": 12}[name]
    args = ["--particle", str(code), _fmt(size), _fmt(diameter)]
    if code == 3:
        if p.get("cap_um") is not None:
            args.append(_fmt(p["cap_um"]))
        if name == "rosette_custom":
            args.append("--rosette-joined")
        return args, (2, 2)
    if code == 10:
        if p["cavity_deg"] >= math.degrees(math.atan2(size, diameter)):
            raise ValueError("Угол полости должен быть меньше arctan(L/D)")
        args.append(_fmt(p["cavity_deg"]))
    if code == 12:
        args.append("2")
        return args, (1, 1)
    return args, (2, 6)


def effective_tolerances(params, *, backend="cuda"):
    """Preview the native target and envelopes. All quantities are percentages."""
    values = {f["key"]: _read(params.get(f["key"]), f) for f in FIELDS if f["key"].endswith("_percent")}
    overall = values["tolerance_percent"]
    opts = params.get("advanced", {})
    if not isinstance(opts, dict):
        raise ValueError("Расширенные параметры должны быть объектом")
    automatic_depth = opts.get("max-reflections") in (None, "") and opts.get("fullauto-depth-search") != "off"
    execution_reserve = 1/1024 if backend == "cuda" or opts.get("fullauto-resources") == "auto" else 0
    raw_share = opts.get("fullauto-depth-percent")
    absolute = values["depth_budget_percent"]
    if absolute is not None and raw_share not in (None, ""):
        raise ValueError("Для глубины задайте либо долю, либо допуск.")
    share = 25 if raw_share in (None, "") else _number(raw_share, "Доля допуска глубины")
    if not 0 < share <= 60:
        raise ValueError("Доля допуска глубины должна быть больше 0 и не выше 60%.")
    depth_fraction = share / 100 if automatic_depth else 0
    orientation_fraction = 1 - depth_fraction - execution_reserve
    limits = [overall]
    if values["angular_budget_percent"] is not None:
        limits.append(values["angular_budget_percent"] * 4)
    if values["orientation_budget_percent"] is not None:
        ceiling = values["orientation_budget_percent"]
        limits.append(ceiling / orientation_fraction if absolute is None else
                      (ceiling + absolute) / (1 - execution_reserve))
    incoherent = params.get("coherence") == "incoherent"
    local = opts.get("fullauto-local-orientations") or "auto"
    noise = values["angular_noise_percent"]
    if noise is not None:
        if not incoherent or local == "off":
            raise ValueError("Угловой шум требует некогерентного расчёта с локальными выборками")
        limits.append(noise * 32)
    actual = min(limits)
    if actual / 102400 <= 0:
        raise ValueError("Допуск слишком мал для числового типа контроллера")
    if absolute is not None:
        depth_fraction = absolute / actual
        if depth_fraction > 0.6 + 1e-14:
            raise ValueError(f"Допуск глубины не может превышать 60% фактического допуска ({actual*0.6:.8g}%).")
        depth_fraction = min(depth_fraction, 0.6)
        orientation_fraction = 1 - depth_fraction - execution_reserve
    if automatic_depth and actual / 100 * depth_fraction <= 0:
        raise ValueError("Допуск глубины слишком мал.")
    return dict(requested_percent=overall, effective_percent=actual, interpolation_percent=actual / 4,
                orientation_ceiling_percent=actual * orientation_fraction,
                depth_percent=actual * depth_fraction, depth_share_percent=depth_fraction * 100,
                angular_noise_percent=actual / 32 if incoherent and local != "off" else None,
                angular_noise_requires_local=True)


def _validate_settings(opts, p, backend, symmetry):
    def require(test, message):
        if not test:
            raise ValueError(message)

    require(opts.get("fullauto-depth-start", 6) < opts["fullauto-depth-max"],
            "Для автоподбора нужна начальная глубина ниже предела поиска")
    require(opts.get("fullauto-theta-start", 2) <= opts.get("max-theta-points", 2147483646),
            "Начальное число углов превышает предел θ")
    require(opts.get("phi-points", 1) <= opts.get("max-phi-points", 2147483646),
            "Фиксированное число φ превышает предел")
    cap = opts.get("max-orientations", 67108864)
    require(opts.get("fullauto-initial", 512) <= cap and opts.get("fullauto-min-correction", 1) <= cap,
            "Старт или минимум поправки превышает предел ориентаций. Для предела ниже 512 задайте старт явно")
    require(opts.get("fullauto-incremental") != "off" or "fullauto-orientation-block" not in opts,
            "Размер блока требует инкрементального отбора ориентаций")
    require(opts.get("fullauto-work-queue") != "on" or opts.get("fullauto-angular-cache") != "off",
            "Очередь блоков требует угловой кэш")
    require(opts.get("fullauto-polarization-controls") != "on" or opts.get("fullauto-analytic-controls") != "off",
            "Поляризационные контроли требуют аналитических контролей")
    require(opts.get("fullauto-analytic-controls") != "on" or p["ri_real"] >= 1,
            "Аналитические контроли требуют n ≥ 1")
    require(opts.get("fullauto-physics-audit") != "on" or opts["fullauto-depth-max"] <= 28,
            "Проверка n+2 требует глубину не больше 28")
    require(opts.get("fullauto-symmetry-checks") != "off" or symmetry,
            "Отключение проверок требует явно известной симметрии")
    require(backend == "cuda" or opts.get("fullauto-trace-backend") in (None, "cpu", "auto"),
            "Выбранный режим трассировки требует CUDA")


def build_arguments(params, *, backend="cuda", geometry_file=None, host=None):
    """Return argument tokens for a new calculation, before scheduler placement."""
    if not isinstance(params, dict) or backend not in ("cuda", "cpu"):
        raise ValueError("Требуются объект параметров и допустимый backend")
    name = params.get("shape", "droxtal")
    if not isinstance(name, str) or name not in SHAPE_BY_NAME:
        raise ValueError("Неизвестная форма частицы")
    fields = FIELDS + SHAPE_BY_NAME[name]["fields"]
    keys = {f["key"] for f in fields} | {"shape", "advanced", "delete_checkpoint"}
    if type(params.get("delete_checkpoint", False)) is not bool:
        raise ValueError("Для удаления чекпоинта укажите логическое значение.")
    if name == "uploaded":
        keys.update(("particle_id","particle_name"))
    if params.keys() - keys:
        raise ValueError("Неизвестный параметр: " + ", ".join(sorted(params.keys() - keys)))
    p = {f["key"]: _read(params.get(f["key"]), f) for f in fields}
    optical = next(((n, k) for w, n, k in WAVES if w == p["wavelength_um"]), None)
    for i, key in enumerate(("ri_real", "ri_imag")):
        if params.get(key) in (None, ""):
            if optical is None:
                raise ValueError("Для выбранной длины волны задайте обе части показателя преломления")
            p[key] = optical[i]
    if p["theta_min"] >= p["theta_max"]:
        raise ValueError("Углы должны удовлетворять 0 ≤ θ начала < θ конца ≤ 180°")
    budgets = effective_tolerances(params, backend=backend)
    eps = budgets["effective_percent"] / 100
    geometry, symmetry = _dimensions(name, p, geometry_file)
    joined = "--rosette-joined" in geometry
    opts = dict(CAMPAIGN)
    opts["fullauto-mirror"] = "off" if name in ("arb","uploaded") else "auto"
    opts["fullauto-symmetry-checks"] = "off" if symmetry else "on"
    if joined:
        opts["fullauto-mirror"] = "on"
        opts["fullauto-depth-sharing"] = "off"
    opts["fullauto-trace-backend"] = "auto" if joined and not SERVERS.get(host, {}).get("rosette_trace_cpu") and backend == "cuda" else "cpu"
    advanced = params.get("advanced", {})
    option_fields = {f["key"]: f for f in _advanced_fields()}
    if not isinstance(advanced, dict) or advanced.keys() - option_fields.keys():
        raise ValueError("Неизвестный расширенный параметр")
    for key, raw in advanced.items():
        value = _read(raw, option_fields[key])
        if value is not None:
            opts[key] = value
    if p["depth_budget_percent"] is not None:
        opts["fullauto-depth-percent"] = budgets["depth_share_percent"]
    if p["angular_noise_percent"] is not None:
        opts["fullauto-local-orientations"] = "on"
    _validate_settings(opts, p, backend, symmetry)
    args = ["--method", "po", "--backend", backend] + geometry
    if p["coherence"] == "incoherent":
        args.append("--incoherent")
    args.extend(["--wavelength-um", _fmt(p["wavelength_um"]), "--ri", _fmt(p["ri_real"]), _fmt(p["ri_imag"])])
    if symmetry:
        args.extend(["--symmetry", *map(str, symmetry)])
    args.extend(["--fullauto", _fmt(eps), "--fullauto-theta-range", _fmt(p["theta_min"]), _fmt(p["theta_max"])])
    for key, value in opts.items():
        args.extend(["--" + key, _fmt(value)])
    if backend == "cuda":
        args.append("--orientation-pipeline")
    if params.get("delete_checkpoint"):
        args.append("--fullauto-delete-checkpoint")
    return args + ["--close"]


# CLI reference, generated from the installed controller's option table.
# (name, aliases, argument syntax, group, help, debug-only, fullauto policy)
_CLI_REFERENCE = [
    ('method', (), 'MODE', 'Method', 'Calculation method: po or go.', False, 'fixed'),
    ('po', (), '', 'Method', 'Compatibility switch equivalent to --method po.', False, 'fixed'),
    ('go', (), '', 'Method', 'Compatibility switch equivalent to --method go.', False, 'fixed'),
    ('incoherent', ('--incoh',), '', 'Method', 'Accumulate a Mueller matrix per beam instead of summing Jones amplitudes coherently.', False, 'fixed'),
    ('karczewski', (), '', 'Method', 'Use the experimental Karczewski polarization rotation.', True, 'fixed'),
    ('legacy-sign', ('--legacy_sign',), '', 'Method', 'Use the legacy positive Fresnel sign convention.', True, 'fixed'),
    ('particle', ('-p',), 'TYPE PARAMETERS...', 'Particle and physics', 'Create a built-in particle: 1 L D hexagonal; 2 L D bullet; 3 L D [CAP] rosette; 4 SCALE droxtal; 10 L D CAVITY_DEG concave hexagonal; 12 L D 2 two-column aggregate; 999 SCALE fixed aggregate.', False, 'fixed'),
    ('rosette-joined', ('--rosette_joined',), '', 'Particle and physics', 'Join the six tips of built-in bullet rosette 3 at the common center.', False, 'fixed'),
    ('particle-file', ('--pf',), 'FILE', 'Particle and physics', 'Load particle geometry from FILE.', False, 'fixed'),
    ('resize-dmax-um', ('--rs',), 'DMAX', 'Particle and physics', 'Resize a file particle to Dmax in micrometers; requires --particle-file.', False, 'fixed'),
    ('k-eq', ('--k_eq',), 'K', 'Particle and physics', 'Scale the particle to equivalent-volume size parameter K = 2*pi*r_eq/lambda.', False, 'fixed'),
    ('refractive-index', ('--ri',), 'REAL IMAG', 'Particle and physics', 'Complex refractive index. REAL must be positive; IMAG is the absorption term.', False, 'fixed'),
    ('wavelength-um', ('-w',), 'LAMBDA', 'Particle and physics', 'Positive wavelength in micrometers.', False, 'fixed'),
    ('max-reflections', ('-n',), 'N', 'Particle and physics', 'Maximum internal reflection/refraction depth in [0, 30]; default 6.', False, 'fixed'),
    ('absorption', ('--abs',), '', 'Particle and physics', 'Enable absorption accounting explicitly. A nonzero imaginary refractive index also enables it.', False, 'fixed'),
    ('abs-points', ('--abs_points',), 'N|all', 'Particle and physics', 'Absorption samples per polygon: positive integer or all.', False, 'fixed'),
    ('symmetry', ('--sym',), 'BETA_FACTOR GAMMA_FACTOR', 'Particle and physics', 'Override particle symmetry using positive integer beta and gamma factors in supported averaged PO modes.', False, 'fixed'),
    ('geometry', (), 'MODE', 'Geometry', 'Geometry classification: auto, convex, or nonconvex.', False, 'fixed'),
    ('force-nonconvex', ('--forced_nonconvex',), '', 'Geometry', 'Compatibility switch equivalent to --geometry nonconvex.', False, 'fixed'),
    ('force-convex', ('--forced_convex',), '', 'Geometry', 'Compatibility switch equivalent to --geometry convex.', False, 'fixed'),
    ('beam-area-ratio', ('-r',), 'RATIO', 'Geometry', 'Small-fragment area ratio, at least 1. The legacy default is 100; use --cutoff-profile off to disable this simplification.', False, 'fixed'),
    ('save-geometry', ('--save_geometry', '--save-particle'), 'FILE', 'Geometry', 'Save the effective, scaled particle in the native text format and continue the calculation.', False, 'fixed'),
    ('fixed-orientation', ('--fixed',), 'BETA_DEG GAMMA_DEG', 'Orientation', 'Trace one fixed beta/gamma orientation in degrees.', False, 'unsupported'),
    ('euler-grid', ('--random',), 'NBETA NGAMMA', 'Orientation', 'Regular beta by gamma orientation grid. This replaces the misleading legacy name --random.', False, 'unsupported'),
    ('monte-carlo', ('--montecarlo',), 'N', 'Orientation', 'Monte Carlo orientation average with N samples.', False, 'unsupported'),
    ('orientation-file', ('--orientfile',), 'FILE', 'Orientation', 'Read one beta/gamma pair in degrees per data line from FILE.', False, 'unsupported'),
    ('deduplicate-orientations', ('--deduplicate_orientations',), '', 'Orientation', 'Trace exact duplicate CPU PO orientation-file angles once and sum their original weights.', False, 'unsupported'),
    ('parallel-trace', ('--parallel_trace',), '', 'Orientation', 'Trace CPU PO orientation-file entries in parallel using --threads; default is serial tracing.', False, 'unsupported'),
    ('analytic-backscatter', ('--analytic_backscatter',), '', 'Orientation', 'Average physical return-strip phases analytically and sample full coherent M11 minus that control at exactly 180 degrees; real-index convex prisms, CPU/CUDA Sobol/Hammersley/lattice/Euler quadrature.', False, 'unsupported'),
    ('analytic-return-order', ('--analytic_return_order',), 'K', 'Orientation', 'Include return-image self terms p+q <= K+1 in the analytic backscatter control; 1..8, default 1. Cross-family interference remains in the full numerical residual.', False, 'unsupported'),
    ('haar-alpha', ('--haar_alpha',), '', 'Orientation', 'Sample laboratory alpha with a third Owen-Sobol dimension in PO CPU/CUDA Sobol runs, producing full Haar orientation samples.', False, 'fixed'),
    ('haar-mirror-audit', ('--haar_mirror_audit',), '', 'Orientation', 'Trace both partners of each half-gamma Haar point: (beta,gamma,alpha) and (beta,Gamma-gamma,-alpha). GO supports nonabsorbing built-in types 1/10 with analytic alpha. N is base points, total traces 2*N; compare with --mirror-gamma at N.', False, 'unsupported'),
    ('analytic-facet-average', ('--analytic_facet_average',), '', 'Orientation', 'Apply analytic reflected-facet and projected-shadow orientation kernels to M11 at all scattering angles; PO CPU/CUDA with --haar-alpha or full SO(3) quaternion samples.', False, 'fixed'),
    ('analytic-shadow-control', ('--analytic_shadow_control',), 'MODEL', 'Orientation', 'Shadow control for analytic facet averaging: facets (default), circular, or off; both shadow models retain full MBS corrections in the residual.', False, 'fixed'),
    ('analytic-facet-samples', ('--analytic_facet_samples',), '', 'Output', 'Write per-orientation, per-angle raw and physical control values for --analytic-facet-average.', False, 'unsupported'),
    ('analytic-mean-cache', ('--analytic_mean_cache',), 'FILE', 'Orientation', 'Reuse verified physical analytic means for identical geometry/index/wavelength/grid/models; process-locked and input-hashed cache.', False, 'fixed'),
    ('analytic-mean-reference-grid', ('--analytic_mean_reference',), 'FILE', 'Orientation', 'Compute/cache facet means on a fixed reference theta grid, selecting current rows from it. Every current theta must be present; requires --analytic-facet-average.', False, 'unsupported'),
    ('analytic-mean-threads', ('--analytic_mean_threads',), 'N', 'Orientation', 'CPU threads for analytic mean preparation, independent of tracing threads; positive integer. Fullauto selects a separate CPU budget unless explicitly fixed.', False, 'fixed'),
    ('analytic-control-weights', ('--analytic_control_weights',), 'FILE', 'Orientation', 'Frozen independent-pilot reflection/shadow coefficients per theta; requires --analytic-facet-average.', False, 'unsupported'),
    ('orientation-pipeline', ('--orientation_pipeline',), '', 'Orientation', 'Overlap CPU preparation of the next Haar/SO3 chunk with current CUDA diffraction; uses two host chunks.', False, 'fixed'),
    ('profile-phases', ('--profile_phases',), '', 'Output', 'Write CPU preparation, diffraction, analytic controls and overlap timings for weighted orientation runs.', False, 'native equivalent'),
    ('analytic-azimuth-gaussian', ('--analytic_azimuth_gaussian',), '', 'Orientation', 'Experimental internal-beam Gaussian aperture control with exact Bessel azimuth means; requires --analytic-facet-average and preserves the full coherent residual.', False, 'unsupported'),
    ('diffraction-sampling', ('--diffraction_sampling',), 'Q', 'Orientation', 'Use Q angular intervals per diffraction scale xi=0.69*lambda/lmax for both grids; lmax is the longest particle-facet edge. Individual flags may override either grid.', False, 'unsupported'),
    ('orientation-diffraction-sampling', ('--orientation_diffraction_sampling',), 'Q', 'Orientation', 'Use Q orientation intervals per diffraction scale: delta_beta and delta_gamma are approximately xi/Q.', False, 'unsupported'),
    ('diffraction-grid', ('--oldauto',), 'DIVISOR', 'Orientation', 'Legacy physics-based orientation grid. Prefer --diffraction-sampling or --orientation-diffraction-sampling.', True, 'unsupported'),
    ('sobol', (), 'N', 'Orientation', 'Sobol quasi-random orientation set with N samples.', False, 'unsupported'),
    ('so3-quaternion', ('--so3_quat',), 'N', 'Orientation', 'Symmetry-reduced Hammersley sampling of isotropic SO(3): N beta/gamma particle orientations, with the laboratory alpha integral evaluated by scattering azimuth.', False, 'unsupported'),
    ('so3-mirror-audit', ('--so3_mirror_audit',), '', 'Orientation', 'For an even full-gamma --so3-quaternion N validation run, trace N/2 half-domain Hammersley points and their explicit reflected partners; compare with N/2 --mirror-gamma.', False, 'unsupported'),
    ('so3-full-quaternion', ('--so3_full_quat',), 'N', 'Orientation', 'Audit mode: Hammersley samples directly on the full SO(3) with Shoemake unit quaternions; particle symmetry is intentionally not used.', False, 'unsupported'),
    ('sobol-seed', ('--sobol_seed',), 'N SEED', 'Orientation', 'Sobol orientations with an explicit nested Owen scramble seed.', False, 'unsupported'),
    ('sobol-offset', ('--sobol_offset',), 'INDEX', 'Orientation', 'Start a Haar Owen-Sobol block after INDEX preceding points; requires --sobol-seed and --haar-alpha.', False, 'unsupported'),
    ('so3-rule', ('--so3_rule',), 'FILE', 'Orientation', 'Full SO(3) weighted Haar cubature file: BETA_DEG GAMMA_DEG ALPHA_DEG WEIGHT. Nonnegative weights sum to one; no assumed geometry symmetry.', False, 'unsupported'),
    ('sobol-ring', ('--sobol_ring',), 'NBETA NGAMMA', 'Orientation', 'Sobol beta samples combined with shifted uniform gamma rings.', False, 'unsupported'),
    ('hammersley', (), 'N', 'Orientation', 'Hammersley low-discrepancy orientation set.', False, 'unsupported'),
    ('lattice', (), 'N', 'Orientation', 'Rank-1 lattice orientation set with an automatically selected generator.', False, 'unsupported'),
    ('lattice-generator', ('--lattice_z',), 'N Z', 'Orientation', 'Rank-1 lattice orientation set with explicit generator Z.', False, 'unsupported'),
    ('euler-quadrature', ('--euler_quad',), 'NBETA NGAMMA', 'Orientation', 'Gauss quadrature in cos(beta) with periodic gamma samples.', False, 'unsupported'),
    ('euler-adaptive', ('--euler_adapt',), 'NBETA NGAMMA_MAX', 'Orientation', 'Gauss beta quadrature with an adaptive gamma count per beta ring.', False, 'unsupported'),
    ('adaptive-euler-grid', ('--adaptive_euler',), 'EPS', 'Orientation', 'Converge N_beta and N_gamma independently, repeat coordinate refinement, and verify a joint refinement.', False, 'unsupported'),
    ('adaptive-orientations', ('--adaptive',), 'EPS', 'Orientation', 'Converge only Sobol N to EPS; theta, phi, and reflection depth stay fixed. At its standalone cap it warns and writes the best result instead of failing.', False, 'unsupported'),
    ('auto', (), 'EPS', 'Orientation', 'Jointly converge phi, theta, and Sobol orientation sampling to EPS while keeping reflection depth fixed.', False, 'unsupported'),
    ('autofull', (), 'EPS', 'Orientation', 'Legacy joint convergence of reflection depth, phi, theta, and Sobol orientations to EPS.', False, 'unsupported'),
    ('fullauto', (), 'EPS', 'Orientation', 'Self-contained adaptive controller with explicit-setting priority. PO uses Haar/MLMC and interpolation; GO uses CPU, fixed solid-angle bins and analytic alpha. Eight scrambles; optional periodic checkpoints.', False, 'controller'),
    ('fullauto-layout', ('--fullauto_layout',), 'MODE', 'Output', 'Result directory layout: legacy (default) or compact. Compact places controller state in work/ and publishes config.json, status.json and atomic latest -> results/. Use a new directory; same command resumes it.', False, 'controller'),
    ('fullauto-storage', ('--fullauto_storage',), 'MODE', 'Output', 'Fullauto working storage: memory (default for new runs) or legacy (durable per-block files). Existing legacy outputs automatically retain legacy storage; conversion requires a new output directory.', False, 'controller'),
    ('fullauto-checkpoint-seconds', ('--fullauto_checkpoint_seconds',), 'SECONDS', 'Output', 'Fullauto memory-mode recovery snapshot interval, nonnegative integer. Default 0 disables recovery snapshots; --checkpoint supplies 300 unless this interval is explicit.', False, 'controller'),
    ('fullauto-delete-checkpoint', ('--fullauto_delete_checkpoint',), '', 'Output', 'После сходимости и проверки итоговых файлов удалить чекпоинт этого расчёта. При прерывании или недостигнутом допуске он сохраняется.', False, 'controller'),
    ('fullauto-memory-mib', ('--fullauto_memory_mib',), 'MIB', 'Output', 'Positive RAM budget for fullauto working-file storage, default 512 MiB per controller. Overflow uses temporary block storage; this is not a recovery checkpoint or the total process RAM limit.', False, 'controller'),
    ('go-fullauto-worker', ('--go_fullauto_worker',), '', 'Output', 'Internal GO controller product: full-precision finite bins and separate full Mueller delta matrices.', True, 'unsupported'),
    ('fullauto-initial-model', ('--fullauto_initial_model',), 'MODE', 'Orientation', 'Automatic initial budget: empirical (default, completed-data size model) or xi (legacy fine beta/gamma proxy). Explicit fullauto-initial wins.', False, 'controller'),
    ('fullauto-depth-pilot', ('--fullauto_depth_pilot',), 'N', 'Orientation', 'Initial per-seed paired-depth pilot, power of two, default min(512, production initial). Independent of production budget.', False, 'controller'),
    ('fullauto-depth-order', ('--fullauto_depth_order',), 'MODE', 'Orientation', 'Depth tuning order: auto (sampling-first for CUDA, depth-first for CPU), sampling-first, depth-first. GO uses depth-first.', False, 'controller'),
    ('fullauto-depth-search', ('--fullauto_depth_search',), 'MODE', 'Orientation', 'Select reflection depth with paired comparisons: on by default when max-reflections is omitted; off fixes the start depth. Explicit max-reflections remains fixed.', False, 'controller'),
    ('fullauto-depth-start', ('--fullauto_depth_start',), 'N', 'Orientation', 'Automatic depth search start, default 6; requires no explicit max-reflections.', False, 'controller'),
    ('fullauto-depth-percent', ('--fullauto_depth_percent',), 'PERCENT', 'Orientation', 'Доля общего допуска на глубину в процентах. Больше 0 и до 60 включительно, по умолчанию 25.', False, 'controller'),
    ('fullauto-depth-max', ('--fullauto_depth_max',), 'N', 'Orientation', 'Automatic depth search ceiling, default 18, at most 28. Validation also evaluates ceiling+2.', False, 'controller'),
    ('fullauto-cpu-workers', ('--fullauto_cpu_workers',), 'N', 'Orientation', 'Fullauto CPU worker processes, 1..8, default 1. Threads are per process; requires CPU backend.', False, 'controller'),
    ('fullauto-pilot', ('--fullauto_pilot',), 'N', 'Orientation', 'Fullauto independent training/validation samples per seed; power of two, default 512.', False, 'controller'),
    ('fullauto-kernel-count', ('--fullauto_kernel',), 'N', 'Orientation', 'Fullauto GPU tuning sample count; power of two, default 256.', False, 'controller'),
    ('fullauto-initial', ('--fullauto_initial',), 'N', 'Orientation', 'Fixed fullauto initial samples per seed, power of two. Default completed-data size model with a 512 floor; bounded by the orientation cap.', False, 'controller'),
    ('fullauto-min-correction', ('--fullauto_correction',), 'N', 'Orientation', 'Fullauto minimum samples per correction and seed; power of two, default 256.', False, 'controller'),
    ('fullauto-max-rounds', ('--fullauto_rounds',), 'N', 'Orientation', 'Fullauto maximum joint refinement rounds; default 32. Exhaustion returns a nonzero code.', False, 'controller'),
    ('fullauto-theta-range', ('--fullauto_theta_range',), 'TH1 TH2', 'Orientation', 'Angular range in degrees for automatic fullauto theta selection, default 0..180. No explicit point count; incompatible with a supplied scattering/theta grid.', False, 'controller'),
    ('fullauto-refine-window', ('--fullauto_refine_window',), 'TH1 TH2 EPS', 'Orientation', 'Resume an existing PO checkpoint into an isolated angular subdirectory at a new fractional tolerance. Preserve the original command/output; only the selected window is refined and certified. Outside rows remain in the unchanged parent result.', False, 'controller'),
    ('fullauto-theta-audit-count', ('--fullauto_theta_audit',), 'N', 'Orientation', 'Independent dense theta pilot per seed before production. Automatic theta mode defaults to min(pilot,256); explicit grid mode defaults to 0. Zero disables this additional pilot.', False, 'controller'),
    ('fullauto-theta-start', ('--fullauto_theta_start',), 'N', 'Orientation', 'Fullauto initial interpolation support points; default 33, including endpoints.', False, 'controller'),
    ('fullauto-short-packets', ('--fullauto_short_packets',), 'auto|off', 'Orientation', 'CUDA pipeline: cap automatic prepared chunks for short theta packets; explicit chunk and disabled resource search win.', False, 'controller'),
    ('fullauto-audit-angular', ('--fullauto_audit_angular',), 'auto|on|off', 'Orientation', 'Independent PO audit: frozen production-trained angular residual control; auto requires predicted savings, on forces testing, off keeps direct audit. Accuracy gates unchanged.', False, 'controller'),
    ('fullauto-dispatch-threads', ('--fullauto_dispatch_threads',), 'N', 'Orientation', 'CUDA PO only: fix CPU preparation and analytic-mean pools to N without changing checkpoint identities or ordered accumulation. With --fullauto-resume-compatible this explicitly overrides saved thread pools; otherwise conflicts with explicit thread flags. CPU affinity must also allow N cores.', False, 'controller'),
    ('fullauto-dispatch-gpus', ('--fullauto_dispatch_gpus',), 'LIST', 'Orientation', 'Compatible CUDA resume only: dispatch saved work to visible devices. Repeating an index up to four times (0,0,0,0) shares a GPU; requires --fullauto-dispatch-threads per worker and divides automatic RAM/VRAM budgets. Maximum 8 slots. Saved sampling is unchanged.', False, 'controller'),
    ('fullauto-gpu-workers', ('--fullauto_gpu_workers',), '1|2|4', 'Orientation', 'CUDA PO: internal workers per selected GPU (default 1). Requires explicit per-worker --fullauto-dispatch-threads for 2/4; at most 8 workers and no CPU oversubscription. Automatic RAM/VRAM limits are divided; explicit environment limits are per worker. Resume with the same options, or use compatible dispatch overrides separately.', False, 'controller'),
    ('fullauto-gpus', ('--fullauto_gpus',), 'LIST', 'Orientation', 'Fullauto visible GPU indices or auto (benchmark visible devices); respects CUDA_VISIBLE_DEVICES. Default 0.', False, 'controller'),
    ('fullauto-resources', ('--fullauto_resources',), 'MODE', 'Orientation', 'Benchmark host threads/chunks and estimate saved block size: auto (default), off. Explicit settings win.', False, 'controller'),
    ('fullauto-rotation-symmetry', ('--fullauto_rotation',), 'MODE', 'Orientation', 'Verify fixed-axis body rotations and paired all-Mueller equivalence: auto (default), off. Explicit --symmetry wins.', False, 'controller'),
    ('fullauto-dispatch-pipeline', ('--fullauto_dispatch_pipeline',), 'on', 'Orientation', 'Certified resume execution override: pipeline new native requests without changing saved sampling identities. Requires numerical compatibility of the execution profiles.', False, 'controller'),
    ('fullauto-cutoff-upgrade', ('--fullauto_cutoff_upgrade',), 'staged', 'Orientation', 'Certified resume only: retain completed auto-policy unpruned-target blocks and use staged correction for missing blocks. Requires fullauto-resume-compatible.', False, 'controller'),
    ('fullauto-cutoffs', ('--fullauto_cutoffs',), 'MODE', 'Orientation', 'PO: auto (default balanced base), fast (stronger base), staged (fast/balanced/off), or off. Auto/fast/staged retain matched unpruned-minus-base correction; eight-seed errors include its variance. Explicit cutoffs win. GO requires off here.', False, 'controller'),
    ('verified-rotation-symmetry', ('--verified_rotation',), '', 'Orientation', 'Worker: detect facet-preserving rotations about body z and half turn about x; never trust file symmetry metadata.', False, 'unsupported'),
    ('haar-rotation-audit', ('--haar_rotation_audit',), 'AXIS', 'Orientation', 'Worker: explicitly trace equivalent body-rotation partners, gamma or beta, for paired validation.', False, 'unsupported'),
    ('fullauto-mirror', ('--fullauto_mirror',), 'MODE', 'Orientation', 'Fullauto mirror reduction: auto, on, off. PO verifies geometry and a paired pilot (default auto). GO defaults off; explicit on/auto supports nonabsorbing built-in types 1/10 with parity reconstruction, auto falls back otherwise. --mirror-gamma implies on.', False, 'controller'),
    ('fullauto-symmetry-checks', ('--fullauto_symmetry_checks',), 'MODE', 'Orientation', 'PO fullauto symmetry pilots: on (default), off (user asserts known symmetry; requires explicit --symmetry). Off skips controller mirror pilots, preserves saved orientation domains on resume and does not certify their error.', False, 'controller'),
    ('fullauto-angular-cache', ('--fullauto_angular_cache',), 'MODE', 'Orientation', 'Reuse identical per-seed angular rows when fullauto refines theta: on (default) or off. Recompute only missing angles and rebase M11 to full-grid analytic means.', False, 'controller'),
    ('fullauto-analytic-controls', ('--fullauto_controls',), 'MODE', 'Orientation', 'Facet controls: auto (default, fall back to complete sampled PO on analytic mean limits), on, off. An explicit --analytic-facet-average implies on.', False, 'controller'),
    ('diffraction-autofull', ('--oldautofull', '--oldfullauto'), 'EPS', 'Orientation', 'Jointly converge reflection depth, phi, theta, N_beta, and N_gamma; finish on a regular Euler quadrature grid.', False, 'unsupported'),
    ('fullauto-resume-compatible', ('--fullauto_resume_compatible',), 'OLD_BINARY', 'Orientation', 'Resume an existing 8ae9e85, 89f83a3 or 336ef78 result after verified native-kernel compatible controller fixes. Requires the original binary, identical build profile, inputs and environment.', False, 'controller'),
    ('fullauto-workers', ('--fullauto_workers',), 'MODE', 'Orientation', 'Worker lifetime: auto, persistent, process. Memory storage uses result transport between processes; explicit process requests a fresh worker for each job. Recovery follows the storage/checkpoint policy.', False, 'controller'),
    ('fullauto-trace-backend', ('--fullauto_trace',), 'MODE', 'Orientation', 'PO tracing: auto (also time matched narrow CPU/GPU packets), cpu, resident, hybrid, packet-hybrid. Explicit choice is preserved; unsupported modes retain CPU preparation.', False, 'controller'),
    ('po-prepare-threads', ('--po_prepare_threads',), 'N', 'Orientation', 'PO orientation preparation threads only; ordered matrix accumulation is unchanged. Explicit setting wins over fullauto selection.', False, 'fixed'),
    ('trace-cache-mib', ('--trace_cache_mb',), 'MIB', 'Orientation', 'Cap each process-local CPU prepared-beam and GPU raw-trace cache independently. Persistent defaults to at most 256 MiB each, standalone to 0. Zero disables both.', False, 'fixed'),
    ('po-trace-backend', ('--po_trace_backend',), 'MODE', 'Orientation', 'PO worker tracing: cpu, resident, hybrid, packet-hybrid. Packet-hybrid assigns one seed thread to convex CUDA tracing and the other preparation threads to CPU tracing. Resident/hybrid require CUDA; eligible FP32/FP64 convex coherent or incoherent jobs use GPU tracing, others retain CPU preparation.', False, 'fixed'),
    ('fullauto-work-queue', ('--fullauto_work_queue',), 'MODE', 'Orientation', 'Dispatch independent orientation blocks, angle groups and levels in one worker queue: auto (default; CUDA, including one GPU, or multiple CPU workers), on, off. Sampling and tolerances are unchanged.', False, 'controller'),
    ('fullauto-incremental', ('--fullauto_incremental',), 'MODE', 'Orientation', 'Reuse exact Owen-Sobol prefixes and retain completed orientation blocks in the working store: on (default), off. Recovery snapshots are configured separately.', False, 'controller'),
    ('fullauto-orientation-block', ('--fullauto_orientation_block',), 'N', 'Orientation', 'Maximum working orientation block per production seed; positive power of two, default 65536.', False, 'controller'),
    ('fullauto-local-orientations', ('--fullauto_local',), 'MODE', 'Orientation', 'Per-theta multilevel Sobol budgets: auto (default, cost-gated), on (force local), off (global reference).', False, 'controller'),
    ('fullauto-ratio-accuracy', ('--fullauto_ratios',), 'MODE', 'Orientation', 'Also bound normalized Mij/M11 using paired Fieller intervals: on (default), off.', False, 'controller'),
    ('fullauto-phi-recheck', ('--fullauto_phi_recheck',), 'MODE', 'Orientation', 'Recheck phi after the dense pilot and, once per depth, on persistently noisy working angles with independent cost-gated confirmation: on (default), off. Explicit phi/pilot settings are retained.', False, 'controller'),
    ('fullauto-polarization-controls', ('--fullauto_polar_controls',), 'MODE', 'Orientation', 'Frozen scalar analytic control variates for all Mueller entries, retained only after independent variance validation: on (default), off.', False, 'controller'),
    ('fullauto-final-audit', ('--fullauto_final_audit',), 'MODE', 'Orientation', 'Independent final seed validation: on explicitly enables final checks unless the master is explicitly off. With final-checks on this audit defaults to on; otherwise no final audit.', False, 'controller'),
    ('fullauto-final-checks', ('--fullauto_final_checks',), 'MODE', 'Orientation', 'Final verification policy: off (default) stops after one successful production pass, unless convergence-passes is explicit. On enables configured independent/depth+2/cutoff audits. Startup depth selection and production convergence remain active. Skipped checks are reported as unverified.', False, 'controller'),
    ('fullauto-physics-audit', ('--fullauto_physics_audit',), 'MODE', 'Orientation', 'Compare target depth with depth+2 and requested cutoffs with off: off (default); explicit on enables final checks unless the master is explicitly off. Does not replace requested physics.', False, 'controller'),
    ('fullauto-depth-sharing', ('--fullauto_depth_share',), 'MODE', 'Orientation', 'Share convex beam tracing for paired depths after an all-Mueller equivalence probe: on (default), off. Unsupported geometry uses independent traces.', False, 'controller'),
    ('orientation-prefix-output', ('--orientation_prefix_output',), 'M', 'Orientation', 'Also save the first M equally weighted seeded Haar orientations during this native PO pass. Internal balanced-correction worker option; no additional tracing.', False, 'unsupported'),
    ('paired-depth', ('--paired_depth',), 'LOWER', 'Orientation', 'Also output LOWER-depth coherent or incoherent PO matrices from a shared convex trace; requires seeded Haar Sobol and no diagnostic samples.', False, 'unsupported'),
    ('adaptive-config', ('--adaptive_config',), 'FILE', 'Orientation', 'Load per-parameter adaptive minima, maxima, and tolerances from FILE. Explicit limit flags override the file.', False, 'limit'),
    ('beta-range-deg', ('-b',), 'MIN MAX', 'Orientation', 'Beta range in degrees for --euler-grid.', False, 'unsupported'),
    ('gamma-range-deg', ('-g',), 'MIN MAX', 'Orientation', 'Gamma range in degrees for --euler-grid.', False, 'unsupported'),
    ('owen-average', ('--owen_avg',), 'K', 'Orientation', 'Average K nested Owen final seeds in autofull modes.', False, 'unsupported'),
    ('owen-seeds', ('--owen_seeds',), 'SEED...', 'Orientation', 'Explicit nested Owen seeds for autofull final averaging.', False, 'fixed'),
    ('max-orientations', ('--maxorient',), 'N', 'Orientation', 'Maximum adaptive orientation count; use a power of two.', False, 'limit'),
    ('max-beta-points', ('--max_beta_points',), 'N', 'Orientation', 'Hard upper limit for adaptive N_beta; default 1024.', False, 'unsupported'),
    ('max-gamma-points', ('--max_gamma_points',), 'N', 'Orientation', 'Hard upper limit for adaptive N_gamma; default 2400.', False, 'unsupported'),
    ('orientation-chunk', ('--chunk',), 'N', 'Orientation', 'Maximum orientations or gamma values held in one memory chunk for supported averaged PO modes.', False, 'fixed'),
    ('ring-points', ('--ring_points',), 'N', 'Orientation', 'Legacy density used by --diffraction-grid and adaptive orientation estimates; default 3. It does not affect the new diffraction-sampling flags.', True, 'unsupported'),
    ('mirror-gamma', ('--mirror_gamma',), '', 'Orientation', 'Assert verified numerical mirror symmetry in supported averages, including --so3-quaternion: sample half the default gamma domain and restore the omitted Mueller contribution with its Stokes parity.', False, 'fixed'),
    ('coherent-orientations', ('--coh_orient',), '', 'Orientation', 'Disabled legacy option: coherent averaging across unrelated orientations has no defined relative phase.', True, 'unsupported'),
    ('pole', (), '', 'Orientation', 'At exact beta poles, trace one gamma value and apply the full pole weight.', False, 'unsupported'),
    ('scattering-grid', ('--grid',), 'T1 T2 NPHI NTH | R NPHI NTH', 'Scattering grid', 'Uniform theta range or backscatter cone. NTH is the interval count, so a theta range writes NTH+1 rows.', False, 'fixed'),
    ('theta-grid-file', ('--tgrid',), 'FILE', 'Scattering grid', 'Read a non-uniform theta grid in degrees from FILE.', False, 'fixed'),
    ('auto-theta-grid', ('--auto_tgrid', '--autotgrid'), 'EPS', 'Scattering grid', 'Converge theta interpolation using all Mueller elements and no particle-specific halo angles.', False, 'unsupported'),
    ('diffraction-limit-grid', ('--diffraction_limit_grid',), 'FACTOR', 'Scattering grid', 'Legacy scattering-grid factor: step=FACTOR*0.69*lambda/lmax, where lmax is the longest particle-facet edge. Prefer --diffraction-sampling or --scattering-diffraction-sampling.', True, 'unsupported'),
    ('scattering-diffraction-sampling', ('--scattering_diffraction_sampling',), 'Q', 'Scattering grid', 'Use Q scattering-direction intervals per diffraction scale: delta_theta and equatorial delta_phi are approximately xi/Q.', False, 'unsupported'),
    ('latitude-phi-grid', ('--latitude_phi_grid',), '', 'Scattering grid', 'Use N_phi(theta) proportional to sin(theta), preserving the equatorial diffraction-limit spacing and avoiding pole oversampling.', False, 'unsupported'),
    ('auto-phi', ('--auto_phi', '--autophi'), '', 'Scattering grid', 'Compatibility switch that converges N_phi to the default relative tolerance 0.02.', False, 'unsupported'),
    ('adaptive-phi', ('--adaptive_phi', '--adaptive-alpha'), 'EPS', 'Scattering grid', 'Converge the laboratory alpha average, represented by scattering-azimuth N_phi, to relative tolerance EPS while keeping theta, reflections, and orientation rule fixed.', False, 'unsupported'),
    ('adaptive-reflections', ('--adaptive_reflections',), 'EPS', 'Scattering grid', 'Converge only the internal reflection depth n to relative tolerance EPS.', False, 'unsupported'),
    ('phi-points', ('--nphi', '--alpha-points'), 'N', 'Scattering grid', 'Explicit scattering-azimuth count used for the equivalent laboratory-alpha average. Overrides NPHI embedded in --scattering-grid.', False, 'fixed'),
    ('max-theta-points', ('--max_theta_points',), 'N', 'Scattering grid', 'Hard upper limit for adaptive theta points; default 4097.', False, 'limit'),
    ('max-phi-points', ('--max_phi_points', '--max-alpha-points'), 'N', 'Scattering grid', 'Hard upper limit for adaptive N_phi/N_alpha; rounded down to a multiple of six; default 2400.', False, 'limit'),
    ('convergence-passes', ('--convergence_passes',), 'N', 'Scattering grid', 'Required pass streak: fullauto defaults to 1; other adaptive orientation/phi/reflection/Euler modes default to 2. Explicit N overrides the default. Theta uses interval-error refinement instead.', False, 'limit'),
    ('backscatter-filter-deg', ('--filter',), 'ANGLE', 'Scattering grid', 'Restrict output to a backscattering cone with ANGLE in degrees.', False, 'unsupported'),
    ('backscatter-point', ('--point',), '', 'Scattering grid', 'Unavailable legacy single-point mode; use a narrow backscatter cone instead.', True, 'unsupported'),
    ('backend', (), 'MODE', 'Backend', 'Execution backend: auto, cpu, or cuda.', False, 'fixed'),
    ('gpu', (), '', 'Backend', 'Compatibility switch equivalent to --backend cuda.', False, 'fixed'),
    ('cpu', (), '', 'Backend', 'Compatibility switch equivalent to --backend cpu.', False, 'fixed'),
    ('threads', (), 'N', 'Backend', 'Positive OpenMP host worker count; default is the physical core count.', False, 'fixed'),
    ('fft', (), '', 'Backend', 'Use cuFFT angular interpolation with an automatically selected phi compression factor; requires PO and CUDA.', False, 'unsupported'),
    ('fft-factor', ('--fft_factor',), 'N', 'Backend', 'Enable FFT interpolation and evaluate approximately N times fewer direct phi samples; N must be 1..64.', False, 'unsupported'),
    ('fft-tolerance', ('--fft_tolerance',), 'EPS', 'Backend', 'Enable nested-grid FFT validation; if the estimated relative error exceeds EPS, use the doubled-resolution result.', False, 'unsupported'),
    ('gpu-trace-prefilter', ('--gpu_trace',), '', 'Backend', 'Force CUDA facet ordering and candidate prefiltering for nonconvex tracing; CUDA PO builds enable it automatically.', True, 'fixed'),
    ('no-gpu-trace-prefilter', ('--no_gpu_trace',), '', 'Backend', 'Disable automatic CUDA facet ordering and candidate prefiltering.', True, 'fixed'),
    ('trace-prefilter', ('--trace_prefilter',), '', 'Backend', 'Enable the CPU projected-AABB candidate prefilter for nonconvex tracing.', True, 'fixed'),
    ('no-trace-prefilter', ('--no_trace_prefilter',), '', 'Backend', 'Disable the CPU projected-AABB tracing prefilter.', True, 'fixed'),
    ('trace-prefilter-margin', ('--trace_prefilter_margin',), 'MARGIN', 'Backend', 'Nonnegative projected-AABB prefilter margin.', True, 'fixed'),
    ('trace-prefilter-stats', ('--trace_prefilter_stats',), '', 'Backend', 'Print tracing prefilter candidate counters.', True, 'fixed'),
    ('cutoff-profile', ('--cutoff_profile',), 'MODE', 'Cutoffs', 'Coherent cutoff preset: off, safe, balanced, or fast. Do not combine it with individual cutoff thresholds.', False, 'fixed'),
    ('beam-cutoff', ('--beam_cutoff',), 'EPS', 'Cutoffs', 'Legacy shortcut: reject an output beam when either relative unabsorbed Jones intensity OR relative area is below EPS.', False, 'fixed'),
    ('beam-cutoff-jones', ('--beam_cutoff_j',), 'EPS', 'Cutoffs', 'Skip output beams with relative unabsorbed squared Jones magnitude below EPS; absorption is still applied to the retained field.', False, 'fixed'),
    ('beam-cutoff-area', ('--beam_cutoff_area',), 'EPS', 'Cutoffs', 'Skip output beams with relative projected area below EPS.', False, 'fixed'),
    ('beam-cutoff-importance', ('--beam_cutoff_importance',), 'EPS', 'Cutoffs', 'Skip output beams with relative unabsorbed Jones-intensity times area below EPS.', False, 'fixed'),
    ('trace-cutoff', ('--trace_cutoff',), 'EPS', 'Cutoffs', 'Legacy shortcut: prune a trace branch when either relative Jones intensity OR relative area is below EPS.', False, 'fixed'),
    ('trace-cutoff-jones', ('--trace_cutoff_j',), 'EPS', 'Cutoffs', 'Prune internal beam branches by relative squared Jones magnitude.', False, 'fixed'),
    ('trace-cutoff-area', ('--trace_cutoff_area',), 'EPS', 'Cutoffs', 'Prune internal beam branches by relative area.', False, 'fixed'),
    ('trace-cutoff-importance', ('--trace_cutoff_importance',), 'EPS', 'Cutoffs', 'Prune internal beam branches by relative Jones-intensity times area.', False, 'fixed'),
    ('trace-max-beams', ('--trace_max_beams',), 'N', 'Cutoffs', 'Abort an orientation after N traced beam nodes; zero disables the limit.', False, 'fixed'),
    ('trace-limit-retries', ('--trace_limit_retries',), 'N', 'Cutoffs', 'Retry an orientation that reaches --trace-max-beams N times, preserving all accuracy cutoffs; later orientations reuse the lowest successful allowed retry level.', False, 'fixed'),
    ('trace-retry-factor', ('--trace_retry_factor',), 'FACTOR', 'Cutoffs', 'Multiply --trace-max-beams by FACTOR after each retry; must exceed 1, default 10.', False, 'fixed'),
    ('dmax-grid', ('--multigrid',), 'DMIN DMAX N', 'Multi-size', 'Log-spaced Dmax scan. Serial PO supports selected regular/Sobol rules; use --scan-jobs for other modes, with a file particle.', False, 'unsupported'),
    ('k-eq-grid', ('--multikeq',), 'KMIN KMAX N', 'Multi-size', 'Log-spaced equivalent-size scan. Serial PO supports Euler-grid, diffraction-grid, and diffraction-autofull; use --scan-jobs otherwise.', False, 'unsupported'),
    ('k-eq-list', ('--multikeq_list',), 'FILE', 'Multi-size', 'Read exact positive k_eq values from FILE.', False, 'unsupported'),
    ('scan-jobs', ('--multigrid_parallel',), 'N', 'Multi-size', 'Run a size scan in N child processes; zero selects the count automatically.', False, 'unsupported'),
    ('scan-threads', ('--multigrid_threads',), 'N', 'Multi-size', 'Positive OpenMP thread count per scan child; do not combine it with --threads.', False, 'unsupported'),
    ('gpu-devices', ('--gpu_devices',), 'LIST', 'Multi-size', 'Comma-separated CUDA device indices assigned to scan children.', False, 'unsupported'),
    ('shared-k-eq-batches', ('--multikeq_shared_batches',), '', 'Multi-size', 'Batch nearby k_eq values per GPU and reuse tracing from the largest value.', False, 'unsupported'),
    ('k-eq-batch-ratio', ('--multikeq_batch_ratio',), 'RATIO', 'Multi-size', 'Maximum kmax/kmin ratio in a shared batch; must be at least 1.', False, 'unsupported'),
    ('trajectories', ('--tr',), 'FILE', 'Trajectories', 'Load a trajectory-selection file.', True, 'unsupported'),
    ('all-trajectories', ('--all',), '', 'Trajectories', 'Calculate all loaded trajectories.', True, 'unsupported'),
    ('trajectory-groups', ('--gr',), '', 'Trajectories', 'Write trajectory group diagnostics.', True, 'unsupported'),
    ('extinction-only', ('--extinction_only',), '', 'Output', 'Compute CPU Hammersley forward-OT extinction only: reuse convex ray geometry for all sizes, omit the angular Mueller grid. Ray-energy albedo is explicitly approximate.', False, 'unsupported'),
    ('output', ('-o',), 'PATH', 'Output', 'Output directory/result prefix. Optional placeholders use %[INDEX]OPTION_, for example %0p_.', False, 'fixed'),
    ('close', (), '', 'Output', 'Exit after calculation instead of waiting for input; retained for compatibility.', False, 'fixed'),
    ('no-text-reports', ('--no_text_reports',), '', 'Output', 'Omit duplicate *_log.txt and *_out.txt reports; keep stdout, Mueller matrices and integral TSV files. Automatic for new fullauto workers.', False, 'fixed'),
    ('progress-interval', ('--log',), 'SECONDS', 'Output', 'Nonnegative progress-reporting interval in seconds.', False, 'fixed'),
    ('save-betas', ('--save_betas',), '', 'Output', 'Write intermediate Mueller results for each beta ring.', False, 'unsupported'),
    ('checkpoint', (), '', 'Output', 'Fullauto: enable periodic recovery snapshots (300 s unless fullauto-checkpoint-seconds is explicit). Other supported orientation runs retain native checkpoint save/resume.', False, 'controller'),
    ('jones-output', ('--jones',), '', 'Output', 'Write Jones matrices where the selected PO mode supports them.', False, 'unsupported'),
    ('no-shadow-beam', ('--shadow_off',), '', 'Output', 'Disable the external shadow beam in tracing.', False, 'fixed'),
    ('po-shadow-model', ('--po_shadow_model',), 'MODEL', 'Output', 'PO incident-field aperture: projected (default, previous diffraction model) or surface (coherent fields on illuminated facets, including tangent facets; restores the n=1 null but may worsen finite-contrast accuracy).', False, 'fixed'),
    ('no-shadow-output', ('--noshadow_output',), '', 'Output', 'Also calculate and write the Mueller result without the shadow contribution.', False, 'unsupported'),
    ('full-only', ('--full_only',), '', 'Output', 'Write only the full Mueller output; this is already the default.', True, 'fixed'),
    ('shadow', (), '', 'Output', 'Deprecated compatibility flag with no effect.', True, 'unsupported'),
    ('ot-phase-average', ('--ot_phase_avg',), '', 'Output', 'Average optical-theorem extinction over a far-reference phase period.', True, 'fixed'),
    ('ot-phase-shift', ('--ot_phase_shift',), 'WAVELENGTHS', 'Output', 'Diagnostic optical-theorem far-reference phase shift in wavelengths.', True, 'fixed'),
    ('ot-ping-distance', ('--ot_ping',), 'DISTANCE', 'Output', 'Legacy far-screen optical-theorem phase correction distance.', True, 'fixed'),
    ('allow-experimental-environment', ('--allow_experimental_environment',), '', 'Output', 'Acknowledge and permit active MBS_* environment overrides that can change numerical or physical results; every active variable is recorded in the result log.', True, 'fixed'),
    ('help', ('-h',), '', 'Help', 'Show the supported production options and examples.', False, 'help'),
    ('version', (), '', 'Help', 'Show the source revision and compiled CPU/CUDA feature set.', False, 'help'),
    ('help-debug', (), '', 'Help', 'Show production, legacy, diagnostic, and experimental options.', False, 'help'),
]
FLAGS = {
    name: dict(flag="--" + name, aliases=list(aliases), args=args, group=group,
               help=OPTION_HELP.get(name, help_text), native_help=help_text, debug=debug, fullauto_policy=policy)
    for name, aliases, args, group, help_text, debug, policy in _CLI_REFERENCE
}
