/*
 * Tornado Lab · Flipbook v2 — Bilingual (RU / EN) i18n dictionary & helpers
 * Zero-dependency, instant live switching without reload.
 */
(function () {
  'use strict';

  const UI = {
    ru: {
      brandSub: 'мастер-уравнение · флипбук',
      nav: {
        scene: 'Сцена',
        faq: 'FAQ',
        letters: '20 букв',
        corkscrew: 'Шнек',
        scripts: 'Код',
        verify: 'Проверка',
      },
      topNote: '17 тождеств · 12 проверок · 33 теста',
      introSub: 'мастер-уравнение · живой флипбук',
      stageTitle: 'Конструктор сцены',
      stageSub: 'клик по точке — погружение · тяните — поворот · Shift+драг — лассо-инспектор · двойной клик — сброс',
      liveBadge: 'LIVE 3D',
      stageCaption: 'Схема по замкнутым формулам <code>lab/master_equation.py</code> · горизонтальный масштаб ×2 · анимация ×4 · не прогноз погоды. Навигация и эффекты в духе <a href="https://flipbook.page/" target="_blank" rel="noopener">flipbook.page</a>.',
      hud: {
        trail: 'Лента',
        trailTitle: 'Лента посещённых карточек (T)',
        lasso: 'Лассо',
        lassoTitle: 'Обведите область на сцене (или Shift+драг)',
        lassoActive: 'Обведите точку или область на 3D-сцене…',
        sound: 'Звук',
        soundTitle: 'Звуковые эффекты перелистывания',
        focus: 'Фокус',
        focusTitle: 'Режим полного экрана сцены (F)',
        share: 'Ссылка',
        shareTitle: 'Скопировать точную ссылку на состояние',
        keys: 'Клавиши',
        keysTitle: 'Горячие клавиши (?)',
        builderToggle: 'Панель',
        copied: 'Ссылка скопирована в буфер',
        copyFail: 'Не удалось скопировать ссылку',
        dive: 'Погрузиться в модуль →',
        inspectTitle: 'Инспектор области',
        inspectHint: 'Обведённый объект на 3D-сцене',
        trailEmpty: 'Посещайте модули и карточки — здесь появится лента времени для быстрого возврата.',
        trailHeader: 'Лента времени',
        trailSub: 'перетащите ползунок или кликните кадр для перехода',
        trailClear: 'Очистить',
        close: 'Закрыть',
        sourceChip: 'источник',
        prevCard: '← Назад',
        nextCard: 'Дальше →',
        backToScene: 'Сцена',
        langSwitchTitle: 'Переключить язык (L)',
        shortcutsTitle: 'Горячие клавиши',
        shortcuts: [
          ['T', 'Открыть / скрыть ленту времени (Time-Scrubber)'],
          ['D', 'Включить / выключить лассо-инспектор области'],
          ['L', 'Переключить язык RU ↔ EN'],
          ['F', 'Режим фокуса на 3D-сцене'],
          ['Space', 'Пауза / запуск анимации на сцене'],
          ['← / →', 'Шаг назад / вперёд по ленте посещений'],
          ['Esc', 'Закрыть оверлей или вернуться на сцену'],
          ['?', 'Показать эту подсказку'],
        ],
      },
      builder: {
        title: 'Конструктор сцены',
        operator: 'Оператор',
        operatorSub: 'жмите на слагаемые',
        objects: 'Объекты',
        objectsSub: 'пять частей одной системы',
        pageLink: 'страница →',
        params: 'Параметры',
        paramsSub: 'вектор k',
        sigmaLabel: 'σ — рука винта',
        sigmaPos: '+1 · правый',
        sigmaNeg: '−1 · левый',
        timeLabel: 'Время t — ядра и фаза',
        play: 'Пуск',
        pause: 'Пауза',
        presets: 'Пресеты сцены',
        readouts: 'Живые величины',
        readoutsSub: 'замкнутые формы',
        note: 'Числа пересчитываются формулами <code>lab/master_equation.py</code> в браузере. При базовых значениях: k_h = 0.0094521 рад/м, Ω_p = 0.262606 рад/с, T_wobble = 23.926 с, L_helix = 1788.13 м, w_cs,max = 33.726 м/с. Сцена — схема, не прогноз.',
        reset: 'Сбросить сцену',
      },
      faq: {
        kicker: 'FAQ · визуальный путеводитель',
        title: 'Как работает мастер-уравнение',
        lead: 'Короткие ответы о торнадо-мастер-уравнении: поле, оси, ядра, фаза, конверт, буквы T2 · W · K · H, проверки и код. У многих ответов есть переход на страницу с живым графиком.',
        searchPlaceholder: 'Поиск по вопросам: хирость, прецессия, φ, тесты…',
        searchAria: 'Поиск по FAQ',
        empty: 'Ничего не найдено. Попробуйте «шнек», «хирость», «ядра», «проверка» или «запуск».',
        openPage: 'Открыть визуальную страницу →',
        tiles: [
          ['20', 'букв алфавита', false],
          ['5', 'объектов одной системы', false],
          ['17 <em>/ 17</em>', 'тождеств шнека', true],
          ['12 <em>/ 12</em>', 'проверок сборки', true],
          ['33 + 34', 'теста Python + браузер', true],
        ],
        allGroups: 'Все',
      },
      page: {
        crumbHome: 'Лента',
        crumbFaq: 'FAQ',
        sourceLabel: 'Источник: ',
        openVisual: 'Открыть →',
        relatedFaq: 'Вопросы по теме',
        relatedLinks: 'Куда дальше',
        studioOpenBadge: '3D-студия',
      },
      letters: {
        searchPlaceholder: 'Фильтр по букве, модулю или семейству…',
        allFamilies: 'Все семейства',
        colTerm: 'Буква',
        colFormula: 'Формула',
        colControls: 'Ручки k',
        colModules: 'Модули',
      },
      terms: {
        N_rot: { label: 'u×ω', name: 'N_rot — перенос завихренности (P[u×ω])' },
        B_b: { label: 's·B_b(u)', name: 'B_b — гир-кик Bθ (Phase-Gyre)' },
        C: { label: 'C(u; f)', name: 'C(f) — Кориолис, f = 1/Ro' },
        N: { label: 'N(u)', name: 'N — иглы-заклёпки' },
        Ppi: { label: 'P_π(u; γ)', name: 'P_π — π-иглы-стабилизатор' },
        visc: { label: '−νΔu', name: 'L_visc — вязкость, ν = 1/Re' },
      },
      layers: {
        field: { name: 'Поле u, ω', sub: 'частицы и перенос' },
        axes: { name: 'Оси · спираль A₂(z,t)', sub: 'наклонная ось на стволе' },
        cores: { name: 'Ядра · R_c(t)', sub: 'трубки ядер и рост 4νt' },
        phase: { name: 'Фаза · ψ(z,t)', sub: 'маркер и кольцо прецессии' },
        envelope: { name: 'Конверт · R_env(z,t)', sub: 'max(R₁, |A₂| + R_c2)' },
        labels: { name: 'Подписи-точки', sub: 'клик открывает страницу' },
      },
      params: {
        alphaDeg: { label: 'α — наклон боковой оси', unit: '°' },
        H: { label: 'H — высота ствола (облачная база)', unit: ' м' },
        R1: { label: 'R₁ — радиус ствола', unit: ' м' },
        R2: { label: 'R₂ — радиус бокового ядра', unit: ' м' },
        gamma1: { label: 'Γ₁ — циркуляция ствола', unit: ' м²/с' },
        nu: { label: 'ν_eff — эффективная вязкость', unit: ' м²/с' },
        kappaW: { label: 'κ_w — доля прецессии', unit: '' },
      },
      presets: {
        base: 'Базовый дизайн',
        wide: 'Широкий конус α = 18°',
        thin: 'Тонкий шнек α = 7°',
        fast: 'Быстрый вихрь',
        full: 'Полный оператор',
        env: 'Только конверт T2',
      },
      pinLabels: {
        field: 'Поле',
        axes: 'Оси · шнек',
        cores: 'Ядра',
        phase: 'Фаза',
        envelope: 'Конверт',
      },
      pinSummaries: {
        field: 'Вихревой столб Ламба–Озена: u_θ(r), циркуляция Γ₁ и пиковая скорость V_peak.',
        axes: 'Коническая спираль A₂(z,t) вокруг ствола с углом наклона α и волновым числом k_h.',
        cores: 'Диффузионный рост двух ядер по закону R_c²(t) = R_c0² + 4νt.',
        phase: 'Бегущие гребни фазы ψ(z,t) = σ(k_h·z − Ω_p·t) и прецессия с периодом T_wobble.',
        envelope: 'Воронка-конверт R_env(z,t) = max(R₁, |A₂(z)| + R_c2(z,t)).',
      },
      readoutLabels: {
        kh: 'k_h — волновое число спирали, рад/м',
        khH: 'k_h·H = 2 / tan α',
        om: 'Ω_p — прецессия, рад/с',
        tw: 'T_wobble = 2π / Ω_p, с',
        wm: 'w_cs,max при t = 0, м/с · z/H = ',
        chimax: 'χ_max при β* = 45° (z = H/2)',
        chimean: '⟨χ⟩ = ln 5 / 4',
        cotb: 'cot β на z = H/2',
        rc1: 'R_c1(t) — ствол, м',
        rc2: 'R_c2(H/2, t) — боковое ядро, м',
        envH: 'R_env(H, t) — конверт, м',
        lhl: 'L_helix / L прямой оси, м',
        nres: 'n_res = 2 / (π tan α)',
        rpeak: 'r_peak / R_c (Бюргерс–Ротт)',
        vpeak: 'V_peak1 при r = ',
        gamma2: 'Γ₂ = Γ₁ / φ, м²/с',
      },
      units: { m: 'м', ms: 'м/с', rps: 'рад/с', s: 'с' },
      locale: 'ru-RU',
    },

    en: {
      brandSub: 'master equation · flipbook',
      nav: {
        scene: 'Scene',
        faq: 'FAQ',
        letters: '20 Letters',
        corkscrew: 'Corkscrew',
        scripts: 'Code',
        verify: 'Verify',
      },
      topNote: '17 identities · 12 checks · 33 tests',
      introSub: 'master equation · live flipbook',
      stageTitle: 'Scene Builder',
      stageSub: 'click a pin to dive in · drag to orbit · Shift+drag lasso inspect · double-click reset',
      liveBadge: 'LIVE 3D',
      stageCaption: 'Schematic from closed-form equations <code>lab/master_equation.py</code> · horizontal scale ×2 · time ×4 · not a weather forecast. Navigation & effects inspired by <a href="https://flipbook.page/" target="_blank" rel="noopener">flipbook.page</a>.',
      hud: {
        trail: 'Trail',
        trailTitle: 'Film-strip exploration trail (T)',
        lasso: 'Lasso',
        lassoTitle: 'Circle a region on the scene to inspect (or Shift+drag)',
        lassoActive: 'Draw a loop around any part of the 3D scene…',
        sound: 'Sound',
        soundTitle: 'Toggle synthesized page-flip sounds',
        focus: 'Focus',
        focusTitle: 'Toggle fullscreen scene focus mode (F)',
        share: 'Share',
        shareTitle: 'Copy permalink with current state & language',
        keys: 'Keys',
        keysTitle: 'Keyboard shortcuts (?)',
        builderToggle: 'Panel',
        copied: 'Permalink copied to clipboard',
        copyFail: 'Could not copy link',
        dive: 'Dive into module →',
        inspectTitle: 'Region Inspector',
        inspectHint: 'Focused object on the 3D scene',
        trailEmpty: 'Explore modules and cards — your film-strip trail will appear here so you can scrub back in time.',
        trailHeader: 'Exploration Trail',
        trailSub: 'drag the scrubber or click any frame to time-travel',
        trailClear: 'Clear',
        close: 'Close',
        sourceChip: 'source',
        prevCard: '← Prev',
        nextCard: 'Next →',
        backToScene: 'Scene',
        langSwitchTitle: 'Switch language (L)',
        shortcutsTitle: 'Keyboard Shortcuts',
        shortcuts: [
          ['T', 'Toggle film-strip Time-Scrubber trail'],
          ['D', 'Toggle freehand Lasso region inspector'],
          ['L', 'Switch language RU ↔ EN'],
          ['F', 'Toggle 3D scene focus mode'],
          ['Space', 'Pause / resume scene animation'],
          ['← / →', 'Step backward / forward in your trail'],
          ['Esc', 'Close overlays or return to scene'],
          ['?', 'Show this shortcuts overlay'],
        ],
      },
      builder: {
        title: 'Scene Builder',
        operator: 'Operator',
        operatorSub: 'toggle terms',
        objects: 'Objects',
        objectsSub: 'five parts of one system',
        pageLink: 'open page →',
        params: 'Parameters',
        paramsSub: 'control vector k',
        sigmaLabel: 'σ — helix handedness',
        sigmaPos: '+1 · right-handed',
        sigmaNeg: '−1 · left-handed',
        timeLabel: 'Time t — cores & phase',
        play: 'Play',
        pause: 'Pause',
        presets: 'Scene Presets',
        readouts: 'Live Readouts',
        readoutsSub: 'closed forms',
        note: 'All values are computed live in-browser from <code>lab/master_equation.py</code>. At defaults: k_h = 0.0094521 rad/m, Ω_p = 0.262606 rad/s, T_wobble = 23.926 s, L_helix = 1788.13 m, w_cs,max = 33.726 m/s. Visual schematic, not a forecast.',
        reset: 'Reset Scene',
      },
      faq: {
        kicker: 'FAQ · visual guide',
        title: 'How the Master Equation Works',
        lead: 'Concise answers about the tornado master equation: field, axes, cores, phase, envelope, letters T2 · W · K · H, verification checks, and code. Most answers jump straight to a live interactive page.',
        searchPlaceholder: 'Search questions: chirality, precession, φ, tests…',
        searchAria: 'Search FAQ',
        empty: 'No matches found. Try "corkscrew", "chirality", "cores", "verify", or "run".',
        openPage: 'Open visual page →',
        tiles: [
          ['20', 'alphabet letters', false],
          ['5', 'objects, one system', false],
          ['17 <em>/ 17</em>', 'corkscrew identities', true],
          ['12 <em>/ 12</em>', 'assembly checks', true],
          ['33 + 34', 'Python + browser tests', true],
        ],
        allGroups: 'All',
      },
      page: {
        crumbHome: 'Scene',
        crumbFaq: 'FAQ',
        sourceLabel: 'Source: ',
        openVisual: 'Open →',
        relatedFaq: 'Related Questions',
        relatedLinks: 'Explore Next',
        studioOpenBadge: '3D Studio',
      },
      letters: {
        searchPlaceholder: 'Filter by letter, module, or family…',
        allFamilies: 'All families',
        colTerm: 'Letter',
        colFormula: 'Formula',
        colControls: 'Controls k',
        colModules: 'Modules',
      },
      terms: {
        N_rot: { label: 'u×ω', name: 'N_rot — rotational vorticity transport (P[u×ω])' },
        B_b: { label: 's·B_b(u)', name: 'B_b — Bθ phase-gyre kick' },
        C: { label: 'C(u; f)', name: 'C(f) — Coriolis term, f = 1/Ro' },
        N: { label: 'N(u)', name: 'N — rivet needles' },
        Ppi: { label: 'P_π(u; γ)', name: 'P_π — π-needle stabilizer' },
        visc: { label: '−νΔu', name: 'L_visc — viscosity, ν = 1/Re' },
      },
      layers: {
        field: { name: 'Field u, ω', sub: 'particles & transport' },
        axes: { name: 'Axes · helix A₂(z,t)', sub: 'tilted axis on trunk' },
        cores: { name: 'Cores · R_c(t)', sub: 'core tubes & 4νt growth' },
        phase: { name: 'Phase · ψ(z,t)', sub: 'wave crest & precession ring' },
        envelope: { name: 'Envelope · R_env(z,t)', sub: 'max(R₁, |A₂| + R_c2)' },
        labels: { name: 'Interactive pins', sub: 'click to dive deeper' },
      },
      params: {
        alphaDeg: { label: 'α — lateral axis tilt', unit: '°' },
        H: { label: 'H — trunk height (cloud base)', unit: ' m' },
        R1: { label: 'R₁ — trunk core radius', unit: ' m' },
        R2: { label: 'R₂ — lateral core radius', unit: ' m' },
        gamma1: { label: 'Γ₁ — trunk circulation', unit: ' m²/s' },
        nu: { label: 'ν_eff — effective viscosity', unit: ' m²/s' },
        kappaW: { label: 'κ_w — precession fraction', unit: '' },
      },
      presets: {
        base: 'Base design',
        wide: 'Wide cone α = 18°',
        thin: 'Thin helix α = 7°',
        fast: 'Fast vortex',
        full: 'Full operator',
        env: 'Envelope T2 only',
      },
      pinLabels: {
        field: 'Field',
        axes: 'Axes · helix',
        cores: 'Cores',
        phase: 'Phase',
        envelope: 'Envelope',
      },
      pinSummaries: {
        field: 'Lamb–Oseen vortex column: u_θ(r), circulation Γ₁, and peak tangential velocity V_peak.',
        axes: 'Conical helix A₂(z,t) wrapping the trunk with tilt angle α and wavenumber k_h.',
        cores: 'Diffusive growth of both vortex cores following R_c²(t) = R_c0² + 4νt.',
        phase: 'Traveling phase crests ψ(z,t) = σ(k_h·z − Ω_p·t) and precession with period T_wobble.',
        envelope: 'Outer funnel envelope R_env(z,t) = max(R₁, |A₂(z)| + R_c2(z,t)).',
      },
      readoutLabels: {
        kh: 'k_h — helix wavenumber, rad/m',
        khH: 'k_h·H = 2 / tan α',
        om: 'Ω_p — precession rate, rad/s',
        tw: 'T_wobble = 2π / Ω_p, s',
        wm: 'w_cs,max at t = 0, m/s · z/H = ',
        chimax: 'χ_max at β* = 45° (z = H/2)',
        chimean: '⟨χ⟩ = ln 5 / 4',
        cotb: 'cot β at z = H/2',
        rc1: 'R_c1(t) — trunk core, m',
        rc2: 'R_c2(H/2, t) — lateral core, m',
        envH: 'R_env(H, t) — envelope, m',
        lhl: 'L_helix / straight axis, m',
        nres: 'n_res = 2 / (π tan α)',
        rpeak: 'r_peak / R_c (Burgers–Rott)',
        vpeak: 'V_peak1 at r = ',
        gamma2: 'Γ₂ = Γ₁ / φ, m²/s',
      },
      units: { m: 'm', ms: 'm/s', rps: 'rad/s', s: 's' },
      locale: 'en-US',
    },
  };

  /* English metadata overrides for all 19 pages */
  const PAGE_META_EN = {
    field: {
      kicker: 'Object 1 of 5 · Velocity & Vorticity',
      title: 'Field u, ω — Lamb–Oseen Vortex Column',
      lead: 'The base flow is a single viscous vortex column with circulation Γ₁ and core radius R_c. Every other object in the corkscrew builds on this radial profile.',
    },
    axes: {
      kicker: 'Object 2 of 5 · Geometry',
      title: 'Axes · Conical Helix A₂(z, t)',
      lead: 'A secondary vortex axis tilts at angle α and winds around the main trunk at wavenumber k_h = 2 / (H·tan α), forming a conical corkscrew.',
    },
    cores: {
      kicker: 'Object 3 of 5 · Diffusion',
      title: 'Cores · Viscous Growth R_c(t)',
      lead: 'Both vortex cores thicken analytically by exact viscous diffusion: R_c²(t) = R_c0² + 4νt, with no numerical solver required.',
    },
    phase: {
      kicker: 'Object 4 of 5 · Dynamics',
      title: 'Phase · Precession ψ(z, t) = σ(k_h z − Ω_p t)',
      lead: 'Traveling phase crests propagate along the helix as the lateral axis precesses with period T_wobble = 2π / Ω_p.',
    },
    envelope: {
      kicker: 'Object 5 of 5 · Outer Funnel',
      title: 'Envelope · R_env(z, t)',
      lead: 'The visible outer envelope is the pointwise maximum of the trunk radius and the orbiting lateral core edge: max(R₁, |A₂(z)| + R_c2(z,t)).',
    },
    corkscrew: {
      kicker: 'Full Assembly · 5 Objects',
      title: 'Two-Cylinder Corkscrew',
      lead: 'All five analytical objects assembled into one closed-form vortex system: field, helical axis, diffusive cores, phase precession, and funnel envelope.',
    },
    t2: {
      kicker: 'Theorem T2 · Cross-Sections',
      title: 'T2 — Horizontal Slices & Envelope Disks',
      lead: 'Horizontal cross-sections at three heights illustrate how the trunk core, lateral core, and outer envelope combine at every level z.',
    },
    w: {
      kicker: 'Letter W · Precession',
      title: 'W — Precession & Golden Ratio φ Ladder',
      lead: 'Precession rate Ω_p, wobble period T_wobble, and how the Fibonacci circulation quadruple links R₁ / R₂ = φ.',
    },
    k: {
      kicker: 'Letter K · Kelvin Modes',
      title: 'K — Kelvin Bending Wave Spectrum',
      lead: 'Flexural Kelvin waves along the main trunk and Bragg resonance index n_res = 2 / (π tan α) across modes k = 1…4.',
    },
    h: {
      kicker: 'Letter H · Helical Pumping',
      title: 'H — Chirality χ(z) & Corkscrew Pumping w_cs',
      lead: 'Helical chirality peaks at χ_max = 0.5 where helix pitch β* = 45° (z = H/2), driving maximum axial pumping velocity w_cs,max.',
    },
    letters: {
      kicker: 'Alphabet · 20 Terms',
      title: 'The 20 Letters of the Master Operator',
      lead: 'Complete taxonomy of the operator alphabet: family, closed formula, control handles k, and source modules.',
    },
    verify: {
      kicker: 'Verification Protocol',
      title: 'Committed Identities & Assembly Checks',
      lead: 'All 17 corkscrew identities (lab/data/two_cylinder_corkscrew.json) and 12 assembly checks (lab/data/master_equation_assembly.json).',
    },
    scripts: {
      kicker: 'Repository Map',
      title: 'Codebase & Module Architecture',
      lead: 'How lab/master_equation.py, the browser twin, JSON protocols, test suites, and research packages fit together.',
    },
    about: {
      kicker: 'About This Flipbook',
      title: 'Scope, Assumptions & Limits',
      lead: 'Closed-form visual schematic built for intuition and protocol verification — not a CFD simulation or weather forecast.',
    },
    core: {
      kicker: 'Spectral Core',
      title: 'Spectral NS Core & Phase-Gyre',
      lead: 'Rotational vorticity transport P[u×ω], thresholded Bθ phase-gyre kick, Coriolis C(f), and viscous dissipation L_visc.',
    },
    ensemble: {
      kicker: 'Ensemble Layer',
      title: 'Multi-Parameter Ensemble Runs',
      lead: 'Sweep structure across circulation, tilt angle, and viscosity using the shared control vector k.',
    },
    browser: {
      kicker: 'Browser Twin',
      title: 'Client-Side Physics Engine',
      lead: 'Exact TypeScript/JavaScript port of the closed-form Python equations, running live at 60 fps inside your browser.',
    },
    tests: {
      kicker: 'Test Coverage',
      title: 'Automated Verification Suites',
      lead: '33 Python tests and 34 browser twin tests verifying numerical parity with committed protocol constants.',
    },
    research: {
      kicker: 'Research Pack',
      title: 'Documents & Reference Archive',
      lead: 'Structured notes, mathematical derivations, and committed JSON artifacts backing every formula shown here.',
    },
  };

  /* English translations for the 20 letters' descriptions & families */
  const FAMILY_EN = {
    spectral_ns_phase_gyre: 'Spectral NS Core · Phase-Gyre',
    boussinesq_les: 'Boussinesq + Smagorinsky LES',
    two_cylinder_corkscrew: 'Two-Cylinder Corkscrew',
    stabilization_pins: 'Stabilization & Rivet Pins',
    control_forcing: 'Forcing & Control',
    geometry_seed: 'Geometry & φ-Seed',
  };

  /* English FAQ translations keyed by Russian question prefix / index */
  const FAQ_GROUP_EN = {
    'Основы': 'Foundations',
    'Пять объектов': 'Five Objects',
    'Буквы и формулы': 'Letters & Formulas',
    'Проверка и код': 'Verification & Code',
    'Границы': 'Scope & Limits',
  };

  const FAQ_EN = [
    { q: 'What is the tornado master equation?', a: 'A unified symbolic and analytical framework combining the spectral Navier–Stokes core (with Phase-Gyre Bθ kick), Coriolis force, viscous dissipation, and the closed-form two-cylinder corkscrew geometry.' },
    { q: 'Why "one equation" if there are five rows?', a: 'All five components describe one coupled vortex system sharing the same control vector k (α, H, R₁, R₂, Γ₁, ν, κ_w, σ). Each row highlights one physical mechanism.' },
    { q: 'What are the 20 letters and control vector k?', a: 'The master operator is indexed as 20 named terms ("letters") grouped by physical family. The vector k collects the key continuous parameters that shape every derived readout.' },
    { q: 'Which three notation forms are committed?', a: 'Symbolic operator form M(q; k), explicit component form inside lab/master_equation.py, and the closed-form browser twin running live here in JavaScript.' },
    { q: 'Where do φ, the quadruple (13, 13, 21, 21), and θ_b come from?', a: 'The φ-seed initializes branch geometry and Fibonacci circulation ratios (13, 13, 21, 21) so that the trunk-to-lateral ratio follows the golden ratio R₁ / R₂ = φ.' },
    { q: 'How does the Lamb–Oseen velocity profile work?', a: 'Tangential speed grows smoothly inside core radius R_c and decays as 1/r outside, avoiding the singular centerline of a potential vortex.' },
    { q: 'Why does the secondary axis tilt at angle α?', a: 'The tilt α generates a conical helix A₂(z,t) with wavenumber k_h = 2 / (H·tan α), giving the vortex its corkscrew twist and axial pumping.' },
    { q: 'What governs vortex core growth over time?', a: 'Exact viscous diffusion: R_c²(t) = R_c0² + 4νt. Increasing effective viscosity ν_eff or advancing time t smoothly widens both cores.' },
    { q: 'What is precession Ω_p and period T_wobble?', a: 'The helical axis orbits the main trunk at angular rate Ω_p = κ_w · Γ₁ / (2π R₁²), completing one full wobble in T_wobble = 2π / Ω_p seconds.' },
    { q: 'How is the funnel envelope R_env(z, t) defined?', a: 'At each height z, R_env(z,t) = max(R₁, |A₂(z)| + R_c2(z,t)), capturing both the central trunk and the outermost edge of the orbiting lateral core.' },
    { q: 'What does chirality χ(z) measure?', a: 'Local helical pitch efficiency: χ peaks at 0.5 when the helix angle β* equals 45° (mid-height z = H/2). Its height-averaged value is ⟨χ⟩ = ln(5)/4.' },
    { q: 'How does the corkscrew produce axial pumping w_cs?', a: 'The helical wrap converts azimuthal circulation into an upward/downward axial component w_cs whose peak appears at z/H ≈ 0.5 depending on chirality and handedness σ.' },
    { q: 'What is the Kelvin bending wave mode k?', a: 'A flexural wave propagating along the trunk core; its Bragg resonance index n_res = 2 / (π tan α) connects tilt geometry to discrete modes k = 1…4.' },
    { q: 'What do the 17 corkscrew and 12 assembly checks verify?', a: 'They lock exact algebraic and numerical parity between the Python reference implementation and committed JSON protocol files.' },
    { q: 'Does this app run a real CFD fluid simulation?', a: 'No. Every readout and 3D curve is evaluated directly from closed-form analytical expressions for clarity and interactive speed — it is not a numerical solver or weather forecast.' },
    { q: 'How does the interactive flipbook navigation work?', a: 'Inspired by flipbook.page: click any glowing pin to portal-dive into its module, Shift+drag (or tap Lasso) to circle a region for inspection, and press T to scrub back through your exploration trail.' },
  ];

  const FLIPBOOK_ORDER = [
    'field', 'axes', 'cores', 'phase', 'envelope',
    'corkscrew', 't2', 'w', 'k', 'h',
    'letters', 'scripts', 'verify', 'about',
  ];

  let current = 'ru';
  try {
    const saved = localStorage.getItem('tl-lang');
    if (saved === 'en' || saved === 'ru') current = saved;
  } catch (e) { /* ignore storage restrictions */ }

  /* Allow ?lang=en or #/scene?lang=en override on first load */
  try {
    const qs = (location.search || '') + '&' + (location.hash.split('?')[1] || '');
    if (/\blang=en\b/.test(qs)) current = 'en';
    else if (/\blang=ru\b/.test(qs)) current = 'ru';
  } catch (e) { /* ignore */ }

  const listeners = [];

  function get() { return current; }

  function set(lang, opts) {
    if (lang !== 'ru' && lang !== 'en') return;
    if (lang === current && !(opts && opts.force)) return;
    current = lang;
    try { localStorage.setItem('tl-lang', lang); } catch (e) { /* ignore */ }
    document.documentElement.lang = lang;
    listeners.forEach(function (fn) { try { fn(lang); } catch (e) { /* ignore */ } });
  }

  function toggle() {
    set(current === 'ru' ? 'en' : 'ru');
  }

  function onChange(fn) {
    listeners.push(fn);
  }

  function ui() { return UI[current] || UI.ru; }

  function t(path, fallback) {
    const parts = path.split('.');
    let node = UI[current] || UI.ru;
    for (let i = 0; i < parts.length; i++) {
      if (node == null || typeof node !== 'object') return fallback !== undefined ? fallback : path;
      node = node[parts[i]];
    }
    return node !== undefined ? node : (fallback !== undefined ? fallback : path);
  }

  window.FBLang = {
    get: get,
    set: set,
    toggle: toggle,
    onChange: onChange,
    ui: ui,
    t: t,
    PAGE_META_EN: PAGE_META_EN,
    FAMILY_EN: FAMILY_EN,
    FAQ_GROUP_EN: FAQ_GROUP_EN,
    FAQ_EN: FAQ_EN,
    FLIPBOOK_ORDER: FLIPBOOK_ORDER,
  };
})();
