/**
 * Bilingual UI (RU/EN) for the Tornado Lab console.
 *
 * The physics never localizes: constants, certificate values and the
 * protocol numbers are the same in both languages; only the narrative
 * strings, labels and number formatting do. The choice persists in
 * localStorage and drives <html lang>.
 */
import { useCallback, useEffect, useState } from "react";

export type Lang = "ru" | "en";
const STORAGE_KEY = "tornado-lab-lang";

const RU: Record<string, string> = {
  kicker: "TORNADO LAB · 2.7 + 2.8 + 2.10",
  title: "Иглы ствола, устойчивость ядра и решёточный спектр",
  lede: "Кинематографичная сцена — визуализация (фоны и спрайты отрендерены в Blender через Baku). Все числа справа считаются браузерными близнецами сертифицированных модулей репозитория: lab/pi_needles.py (2.7), lab/vortex_core_stability.py (2.8) и вычисленный протокол 2.10 — задача на собственные значения линейзованного Эйлера на решётке 2.2. Самотесты сверяют близнецов с закоммиченными протоколами Python.",
  report: "Отчёт",
  language: "Язык",
  hudTrack: "трек Мура, азимут {deg}°",
  hudMeters: "метры справа — истинные, поперечный сдвиг сжат",
  hudRadar: "вид радара: иглы невидимы (первый момент = 0)",
  play: "Прогон",
  pause: "Пауза",
  reset: "Сброс",
  endOfEvent: "Конец события",
  minutes: "мин",
  timeLabel: "Время",
  steel1200: "сталь 1200",
  perTier: "{n} на ярус",
  steelShown: "сталь видна",
  steelHidden: "сталь скрыта",
  labView: "вид лаборатории",
  radarView: "вид радара",
  rainOn: "дождь",
  rainOff: "без дождя",
  dragCoeff: "Коэффициент сопротивления Cₙ · {v}",
  drift0: "Начальный боковой снос · {v} м/с",
  stabilizerKicker: "СТАБИЛИЗАТОР · 2.7",
  stabilizerNote: "Во столько раз падает боковая скорость за 39 минут Мура. Дожитие {pct}%.",
  gammaNeedles: "γ игл",
  tau: "τ = 1/γ",
  needles: "игл",
  aspect: "удлинение",
  driftLive: "уход с иглами",
  driftGhost: "уход голого",
  speedLive: "скорость меди",
  speedGhost: "скорость голого",
  certOk: "Совпадает с сертификатом Python: γ = 1,373·10⁻³ с⁻¹.",
  certOther: "Пересчитано той же формулой; сертификат снят при 4 иглах и Cₙ = 1.",
  coreKicker: "УСТОЙЧИВОСТЬ ЯДРА · 2.8",
  rankine: "Рэнкин",
  lambOseen: "Лэмб–Озеен",
  rayleighNote: "Φ(r) = 2Ωζ. min Φ = {phi}; {verdict}. Локальный знак — не полное доказательство.",
  rayleighOk: "отрицательных областей нет (знак центробежной устойчивости)",
  rayleighBad: "есть отрицательная область",
  colM: "m",
  colSigma: "σ_m",
  colClass: "класс",
  growing: "рост",
  decaying: "затухание",
  neutral: "нейтр.",
  g0: "g₀",
  nu: "ν",
  needleDamping: "демпфирование игл",
  modalBadge: "σ_m = g₀ − ν(k²+m²) − d_m + cross_m — декларированное замыкание, не задача на собственные значения НС. max σ = {max}: {verdict}.",
  modalBadgeAllDecay: "все моды затухают",
  modalBadgeGrowing: "есть растущая мода",
  kelvinKicker: "ЧАСТОТЫ КЕЛЬВИНА",
  kelvinNote: "Вещественная часть всех 60 собственных чисел равна −γ; на графике только частоты изгиба ωₖ = β|μₖ|. Первая: {omega} рад/с. Иглы сдвигают спектр влево на γ, не перестраивая частоты.",
  eigenKicker: "РЕШЁТОЧНЫЙ СПЕКТР · 2.10",
  eigenTitle: "Линейзованный Эйлер на решётке 2.2",
  eigenNote: "Задача на собственные значения A(q) о сбалансированного состояния 2.6a: абсцисса {abscissa} с⁻¹ (решётка {grid}); фон без вихря {control} с⁻¹. Подписи m — доминирующая азимутальная гармоника собственного вектора (приближённая: декартова решётка не коммутирует с вращением).",
  eigenColFamily: "семейство m",
  eigenColLattice: "решётка, с⁻¹",
  eigenColClosure: "замыкание 2.8, σ_m",
  eigenColVerdict: "верdict",
  verdictBothGrowing: "оба растут",
  verdictBothDecaying: "оба затухают",
  verdictMismatch: "расхождение",
  verdictUndecided: "не решено",
  eigenConfront: "Сверка знаковой структуры замыкания 2.8 с вычисленным спектром: {agree} из {decided} семейств согласованы. Величины намеренно не сравниваются — у замыкания и решётки разные единицы времени.",
  eigenBadge: "Протокол вычислен ARPACK'ом по матрице {nnz} ненулевых; невязка пар ≤ {resid}. Это дискретный ответ на этой сетке, не DNS.",
  scopeKicker: "ЧТО ЭТО НЕ ДОКАЗЫВАЕТ",
  scope1: "Cₙ = 1 не измерен на Муре; γ пропорционален Cₙ.",
  scope2: "R_c — прокси куплета (половина разделения), не ширина по разрушениям; P4 открыт.",
  scope3: "Сцена — визуализация, не физический расчёт; физика живёт в сертификатах модулей.",
  scope4: "Замыкание 2.8 остаётся феноменологическим: 2.10 проверяет его знаковую структуру, но не выводит коэффициенты.",
  scope5: "Шторм идёт {speed} м/с; призрак — мода Голдстоуна.",
  ariaLangSwitch: "Переключить язык",
  ariaNeedleScheme: "Схема одного яруса игл",
  ariaTime: "Время",
};

const EN: Record<string, string> = {
  kicker: "TORNADO LAB · 2.7 + 2.8 + 2.10",
  title: "Trunk needles, core stability and the lattice spectrum",
  lede: "The cinematic scene is visualization (backgrounds and sprites rendered in Blender via Baku). Every number on the right comes from browser twins of the repository's certified modules: lab/pi_needles.py (2.7), lab/vortex_core_stability.py (2.8), and the computed 2.10 protocol — the linearized-Euler eigenproblem on the 2.2 lattice. Selftests check the twins against the committed Python protocols.",
  report: "Report",
  language: "Language",
  hudTrack: "Moore track, bearing {deg}°",
  hudMeters: "meters to the right are true, cross-track shift compressed",
  hudRadar: "radar view: needles invisible (first moment = 0)",
  play: "Run",
  pause: "Pause",
  reset: "Reset",
  endOfEvent: "End of event",
  minutes: "min",
  timeLabel: "Time",
  steel1200: "steel 1200",
  perTier: "{n} per tier",
  steelShown: "steel shown",
  steelHidden: "steel hidden",
  labView: "lab view",
  radarView: "radar view",
  rainOn: "rain on",
  rainOff: "no rain",
  dragCoeff: "Drag coefficient Cₙ · {v}",
  drift0: "Initial cross-track drift · {v} m/s",
  stabilizerKicker: "STABILIZER · 2.7",
  stabilizerNote: "The cross-track speed decays this many times over Moore's 39 minutes. Survival {pct}%.",
  gammaNeedles: "needle γ",
  tau: "τ = 1/γ",
  needles: "needles",
  aspect: "aspect",
  driftLive: "drift with needles",
  driftGhost: "bare drift",
  speedLive: "copper speed",
  speedGhost: "bare speed",
  certOk: "Matches the Python certificate: γ = 1.373·10⁻³ s⁻¹.",
  certOther: "Recomputed with the same formula; the certificate holds at 4 needles and Cₙ = 1.",
  coreKicker: "CORE STABILITY · 2.8",
  rankine: "Rankine",
  lambOseen: "Lamb–Oseen",
  rayleighNote: "Φ(r) = 2Ωζ. min Φ = {phi}; {verdict}. A local sign is not a complete proof.",
  rayleighOk: "no negative regions (centrifugal-stability sign)",
  rayleighBad: "a negative region exists",
  colM: "m",
  colSigma: "σ_m",
  colClass: "class",
  growing: "growing",
  decaying: "decaying",
  neutral: "neutral",
  g0: "g₀",
  nu: "ν",
  needleDamping: "needle damping",
  modalBadge: "σ_m = g₀ − ν(k²+m²) − d_m + cross_m — a declared closure, not a Navier–Stokes eigenproblem. max σ = {max}: {verdict}.",
  modalBadgeAllDecay: "all modes decay",
  modalBadgeGrowing: "a growing mode exists",
  kelvinKicker: "KELVIN FREQUENCIES",
  kelvinNote: "The real part of all 60 eigenvalues equals −γ; the plot shows only the bending frequencies ωₖ = β|μₖ|. First: {omega} rad/s. The needles shift the spectrum left by γ without rebuilding the frequencies.",
  eigenKicker: "LATTICE SPECTRUM · 2.10",
  eigenTitle: "Linearized Euler on the 2.2 lattice",
  eigenNote: "Eigenproblem of A(q) about the balanced 2.6a state: abscissa {abscissa} s⁻¹ (grid {grid}); vortex-free background {control} s⁻¹. The m labels are each eigenvector's dominant azimuthal harmonic (approximate: a Cartesian lattice does not commute with rotation).",
  eigenColFamily: "family m",
  eigenColLattice: "lattice, s⁻¹",
  eigenColClosure: "closure 2.8, σ_m",
  eigenColVerdict: "verdict",
  verdictBothGrowing: "both growing",
  verdictBothDecaying: "both decaying",
  verdictMismatch: "mismatch",
  verdictUndecided: "undecided",
  eigenConfront: "The 2.8 closure's sign structure against the computed spectrum: {agree} of {decided} families agree. Magnitudes are deliberately not compared — the closure and the lattice use different units of time.",
  eigenBadge: "Protocol computed with ARPACK over {nnz} nonzeros; pair residuals ≤ {resid}. This is the discrete answer at this resolution, not DNS.",
  scopeKicker: "WHAT THIS DOES NOT PROVE",
  scope1: "Cₙ = 1 is not measured on Moore; γ scales with Cₙ.",
  scope2: "R_c is a couplet proxy (half the separation), not a damage-survey width; P4 stays open.",
  scope3: "The scene is visualization, not a physics run; the physics lives in the module certificates.",
  scope4: "The 2.8 closure stays phenomenological: 2.10 checks its sign structure but does not derive the coefficients.",
  scope5: "The storm moves at {speed} m/s; the ghost is the Goldstone mode.",
  ariaLangSwitch: "Switch language",
  ariaNeedleScheme: "One needle tier diagram",
  ariaTime: "Time",
};

const DICTS: Record<Lang, Record<string, string>> = { ru: RU, en: EN };

export function translate(lang: Lang, key: string, params?: Record<string, string | number>): string {
  let s = DICTS[lang][key] ?? DICTS.ru[key] ?? key;
  if (params) {
    for (const [k, v] of Object.entries(params)) {
      s = s.replaceAll(`{${k}}`, String(v));
    }
  }
  return s;
}

/** Locale-aware decimal formatting for the current language. */
export function localeNum(lang: Lang, value: number, digits = 2): string {
  return value.toLocaleString(lang === "ru" ? "ru-RU" : "en-US", {
    minimumFractionDigits: digits,
    maximumFractionDigits: digits,
  });
}

/** Locale-aware scientific notation: 1,373·10⁻³ (ru) / 1.373·10⁻³ (en). */
export function localeSci(lang: Lang, value: number): string {
  if (!Number.isFinite(value)) return "—";
  const [head, exp] = value.toExponential(3).split("e");
  const power = Number(exp);
  const mantissa = lang === "ru" ? head.replace(".", ",") : head;
  const sup = String(Math.abs(power))
    .split("")
    .map((d) => "⁰¹²³⁴⁵⁶⁷⁸⁹"[Number(d)])
    .join("");
  return `${mantissa}·10${power < 0 ? "⁻" : ""}${sup}`;
}

export function useLang(): [Lang, (l: Lang) => void] {
  const [lang, setLang] = useState<Lang>(() => {
    try {
      const saved = localStorage.getItem(STORAGE_KEY);
      if (saved === "ru" || saved === "en") return saved;
    } catch { /* private mode etc. */ }
    return "ru";
  });
  useEffect(() => {
    document.documentElement.lang = lang;
    try { localStorage.setItem(STORAGE_KEY, lang); } catch { /* ignore */ }
  }, [lang]);
  const set = useCallback((l: Lang) => setLang(l), []);
  return [lang, set];
}
