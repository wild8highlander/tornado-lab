# train_kit — дообучение и расширение модели Tornado

Положите папку `train_kit/` внутрь `ml-direction/Gemini - Tornado/`, рядом с `Model/`, `JSON/` и `Lora files/`.

## Что уже известно о модели

* `Model/model.vol*` — это **уже слитая** модель: `gemma-3-1b-it` + LoRA A1 + LoRA A2, встроенные в веса.
  `verify_merge.py` проверяет это численно: он пересчитывает `base + scale·B·A` для обоих адаптеров с bf16-округлением и сравнивает результат с весами из репозитория.
* Повторно сливать адаптеры поверх `Model/` нельзя: они применятся дважды.
  Результат проверки на `Model/` из репозитория: 100% элементов совпадают бит в бит, оба адаптера влиты ровно один раз.

## Установка

```bash
pip install -r train_kit/requirements.txt
```

## Шаги

```bash
# 1. Собрать модель из томов и проверить SHA-256
python train_kit/prepare_model.py --out train_kit/work/merged

# 2. (необязательно) Доказать, что A1 и A2 действительно в весах
python train_kit/verify_merge.py --model train_kit/work/merged

# 3. Увеличить число параметров: +8 слоёв, 26 -> 34, 1.00B -> 1.22B
python train_kit/expand_model.py --add-layers 8 --out train_kit/work/expanded

# 4. Обучить (по умолчанию учатся только новые слои)
python train_kit/train.py --model train_kit/work/expanded --out train_kit/work/run1

# 5. Упаковать обратно в тома <= 95 МБ для GitHub
python train_kit/split_volumes.py --model train_kit/work/run1/final --out train_kit/work/release
```

После шага 5 скопируйте `release/Model` и `release/JSON` поверх папок в репозитории.

## Как работает расширение

Новые блоки — это копии соседних слоёв, вставленные равномерно по глубине. Gemma3 масштабирует выход каждого
post-norm на `(1 + weight)`. Если поставить `weight = -1` у `post_attention_layernorm` и `post_feedforward_layernorm`,
выход нового блока становится ровно 0, то есть блок работает как тождество.

Поэтому расширенная модель **сразу** выдаёт те же логиты, что и исходная (проверено: max diff = 0.0). Новые слои
учатся с нуля, не ломая старые знания.

> Обнулять `o_proj`/`down_proj` нельзя: post-norm растягивает любое крошечное обновление до полной амплитуды,
> и первый же шаг оптимизатора разрушает модель (проверено: loss 2.17 → 16.9 за 2 шага).

## Режимы обучения

| `--mode` | Что учится | GPU |
|---|---|---|
| `blocks` (по умолч.) | только новые слои; старые 26 с A1+A2 заморожены | бесплатный T4 16 ГБ |
| `lora` | LoRA на всех линейных слоях, в конце сливается в веса | T4 |
| `full` | все слои (эмбеддинги — только с `--train-embeddings`) | L4 / A10G / L40S, 24 ГБ+ |

* T4 не поддерживает bf16, а Gemma3 переполняется в fp16, поэтому на T4 скрипт сам выбирает fp32.
* После обрыва сессии Colab/Kaggle перезапустите ту же команду с `--resume`.
* `--push-to-hub user/tornado-1.2b` сохраняет результат в приватный репозиторий HF (нужен `HF_TOKEN`).

## Добавление новых данных

```bash
python train_kit/add_data.py my_facts.jsonl --name round2
python train_kit/add_data.py notes.txt                    # блоки через пустую строку
python train_kit/add_data.py --text "f(x=1) => y = 2"
```

Скрипт убирает дубликаты (против исходного корпуса и прошлых добавлений) и пишет `data/manifest.json` с sha256.
`train.py` по умолчанию берёт `JSON/jsonl/tornado_corpus.jsonl` и всё из `train_kit/data/`, поэтому старые данные
повторяются, и модель их не забывает. Форматы описаны в `data/README.md`.

### Следующий раунд

```bash
python train_kit/prepare_model.py --out train_kit/work/merged --no-verify   # после публикации release
python train_kit/train.py --model train_kit/work/merged --out train_kit/work/run2 --mode blocks
```

В режиме `blocks` снова учатся те же добавленные слои (их номера лежат в `expansion.json`). Чтобы добавить ещё
параметров, повторите `expand_model.py` перед обучением.

## Бесплатные GPU

* **Colab / Kaggle**: откройте `tornado_train.ipynb`, выберите GPU T4 и запустите все ячейки.
* **Lightning AI**: обучение продолжается в фоне после закрытия браузера.
  Запускайте из терминала: `nohup python train_kit/train.py ... --resume &`.
