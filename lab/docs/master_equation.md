# Мастер-уравнение торнадо (приложение к единой задаче)

Модуль [`lab/master_equation.py`](../master_equation.py) аналитически
собирает **все алгебраические функции, применённые в единой задаче-ансамбле
`ensemble`** ([`lab/pipeline.py`](../pipeline.py)), в один оператор эволюции
`M(q; k)` и один набор функционалов-метрик. Каждая буква мастер-уравнения —
это уже существующая функция репозитория с её точными коэффициентами; новых
замыканий модуль не вводит и ничего не калибрует.

## 1. Управляющий вектор k (все кнопки)

Каждая кнопка интерфейса и каждый ключ конфига отображается в одно поле
`ControlVector`:

| Кнопка / поле UI | Поле k | Входит в букву |
|---|---|---|
| Физическая ветка (ns/boussinesq/compressible/atmospheric_fv) | `branch` | выбор формы мастер-уравнения |
| Режим: Фазовая гиря Bθ / Контроль / Импульс | `mode` → `s_mode(t)` | 𝓑_b |
| Число Рейнольдса Re ∈ [100, 1600] | `re` → ν = 1/Re | 𝓛_visc |
| Угол θ ∈ [0°, 12°], default θ_b = asin(1/(4π+2√3)) ≈ 3.5765° | `theta` | 𝓑_b |
| Сила гири gain ∈ [0, 1] | `gain` | 𝓑_b |
| Ядро торнадо (сила центрального сида) | `tornado_seed` | φ-seed |
| Кориолис (checkbox) | `rotation`/`coriolis_f_s1`, f = 1/Ro | 𝓒(f) |
| Сетка 16³–48³, затравка, шаг dt, kick_every, gate, δ | `grid, seed, dt, kick_every, gate, delta` | дискретизация всех букв |
| Масштаб вихря 5–40 м/с | `velocity_scale_ms` → u_max | q* (баланс) |
| Зондирование OUN 72357 (12/18 UTC или изотерма) | `sounding_utc` | фон ρ(z), T(z) |
| LES-Смагоринский (checkbox) | `les_enabled`, Cs = 0.12 | 𝓖(Cs) |
| Влага (checkbox) | `moisture` | 𝓜 |
| Шторм-относительный ветер (checkbox) | `ambient_wind` | R2-фрейм |

## 2. Мастер-уравнение: две формы одной задачи

**Спектральная (безразмерная, ns-ветка):**

```text
∂u/∂t = P[ u × ω + s_mode(t)·𝓑_b(u) + 𝓒(u; f) + 𝓝(u; w_f, w_s, w_k)
          + 𝓟_π(u; γ) ] − νΔu ,   ω = curl u ,  ν = 1/Re ,  div u = 0 .
```

**Конечные объёмы (SI, atmospheric_fv-ветка):**

```text
∂q/∂t = −∇·F(q) + ∇·τ(u,T) + 𝓜(q) + 𝓕_s + 𝓒(f) + 𝓖(Cs) + 𝓝(q; w) + 𝓒_hold(q) ,
q = (ρ, ρu, ρe_tot, ρr_v) ,  τ = 2(μ_mol + μ_t)·S_dev ,  μ_t = ρ(Cs Δ)²|S_dev| .
```

**Балансированное торнадо-состояние q\* (ядро сборки):**

```text
u_θ(r) = u_max·(r/rc)·exp(−(r²−rc²)/(2rc²))      — дизайн-профиль, max при r = rc;
Δp(r)  = −½·e·ρ_s·u_max²·exp(−r²/rc²)            — циклострофическая идентичность;
dΔp/dr = ρ·u_θ²/r                                — точное тождество ∀ρ;
ζ(0)   = 2·u_max/rc ;  Γ(R) = 2πR·u_θ(R)         — твёрдое ядро и циркуляция Стокса;
G†G·Δp = −G†·R_h(q*)                             — дискретный градиентно-ветровой баланс;
C(q*)  = −rhs(q*)                                — точная удерживающая сила.
```

## 3. Буквы мастер-оператора и их семейства

| Буква | Семейство | Формула | Кнопки |
|---|---|---|---|
| 𝓝_rot | spectral_ns_phase_gyre | P[u×ω] (ротационная форма) | grid, dt |
| **𝓑_b («поправка b»)** | spectral_ns_phase_gyre | Bθ[u] = u + sin θ_eff (n×u⊥) − (1−cos θ_eff)u⊥; n = ω/√(\|ω\|²+δ²); θ_eff = θ·gain·gate·\|ω\|/√(\|ω\|²+δ²); gate = clip((\|ω\|−q·ω_rms)/ω_rms, 0, 1); s_mode: control→0, gyre→1, pulsed→𝟙[t∈0.75,2.15] | mode, θ, gain, gate, δ, kick_every |
| 𝓒(f) | spectral_ns_phase_gyre | f(v,−u,0), f = 1/Ro | rotation, Ro |
| φ-seed | spectral_ns_phase_gyre | r=(R_branch−a)+a·t², z=z0+h·t, t=±1; Γ=(13,13,21,21)·scale; R1/R2=φ; E(0)=0.5 | circulation_scale, tornado_seed, seed |
| 𝓛_visc | spectral_ns_phase_gyre | νΔu, ν=1/Re | Re |
| 𝓖(Cs) | boussinesq_les | μ_t = ρ(Cs Δ)²\|S_dev\|, Δ=(dx·dy·dz)^⅓ | les, Cs=0.12 |
| 𝓕_FV | atmospheric_fv_si | face = ½(f_L+f_R) − ½a·jump | grid |
| 𝓜 | atmospheric_fv_si | r_v из зондирования; r_vs = r_v/RH; T_v = T·θ_v/θ | moisture, sounding |
| 𝓒(f) SI | atmospheric_fv_si | −f·ẑ×u, f = 8.43·10⁻⁵ с⁻¹ | Coriolis |
| q* , 𝓤_hold | tornado_state | см. блок 2 | velocity_scale |
| 𝓝_иглы | needle_models + needle_coupling | δu = curl A; A += t̂·w_c·ds·e^(−½r²/σ²); a²(t)=a0²+4νt; u_swirl = γ/(2π(r⊥²+a²)) | mix (w_f,w_s,w_k), σ |
| 𝓟_π | pi_needles | γ = n_θ·C_n·V·Π_a·ln(1+Π_ℓ)/(π·R·Π_ℓ) | n_theta |
| 𝓡_radial | radial_fit | Φ(x;α,β) = V_m(1+α/β)x^α/(1+(α/β)x^(α+β)); max Φ = Φ(R_m) = V_m | — |
| 𝓢_core | vortex_core | Φ_R = 2Ωζ; σ_m = g0 − ν(k²+m²) − d_m + cross_m | — |
| 𝓐_lattice | lattice + lattice_eigen | d(dq)/dt = A(q)·dq; абсцисса спектра | — |

## 4. Функционалы-метрики (показатели единого прогона)

```text
E = ½⟨|u|²⟩ ,  Z = ½⟨|ω|²⟩ ,  Ω∞ = ‖ω‖∞ ,
BKM(t) = ∫₀ᵗ Ω∞ dt'  (трапеция: ΔBKM = ½(Ω∞ⁿ+Ω∞ⁿ⁺¹)Δt) ,
ε = ν⟨|ω|²⟩ ,  div_max ,  ΔE_gyre = Σ ΔE_киков ,
Δp_cyclo(x) — циклострофический интеграл профиля Φ,  R_funnel — конденсационное
замыкание,  Spearman ρ против EF-каталога ,  γ_π, τ_π = 1/γ_π .
```

## 5. Численная проверка сборки

`python -m lab.master_equation` пересобирает мастер-уравнение и проверяет
11 идентичностей против закоммиченных протоколов `data/`
(артефакт `data/master_equation_assembly.json`): φ, θ_b, циклострофическая
идентичность, ρ_s протокола, ζ(0), argmax u_θ = rc, Γ(1 км), σ_m (все m),
γ_π, max Φ = V_m, ненулевой след 𝓑_b (ΔE_gyre). Все проверки —
`all_ok = True`; тесты — `tests/test_master_equation.py` (12).

## Ограничения

Мастер-уравнение — точная композиция применённых функций единой задачи,
удобная для аудита полноты (кнопки → буквы → метрики). Это не доказательство
регулярности Навье–Стокса, не валидированная модель торнадо и не прогноз;
все оговорки родительских модулей наследуются дословно.
