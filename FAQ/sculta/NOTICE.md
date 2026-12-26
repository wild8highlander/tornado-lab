# sculta/ — движок Sculta для объёмных 3D-тел

В этой папке лежит **неизменённый** WebAssembly-движок Sculta: он собирает
замкнутые 3D-тела для конструкторов модулей из скриптов `studio-solids.js`.

| Файл | Что это |
|---|---|
| `sculta.wasm` | движок, 2 990 378 байт, `sha256 = 1392ba0f5ca80f8e6409fd5624d656767a8a93ff405be5dfcacc371529299416` |
| `sculta-edge.mjs` | загрузчик WASM для браузера (вариант `edge` из пакета) |
| `LICENSE-SCULTA.txt` | лицензия движка |
| `verify.mjs` | проверка скриптов тел настоящим движком (Node, нужен пакет `sculta-3d`) |

Источник: <https://github.com/wrong-nebula/sculta>, пакет npm `sculta-3d@0.5.1`.

Лицензия движка — **GPL-3.0-or-later** (см. `LICENSE-SCULTA.txt`). Файлы
`sculta.wasm` и `sculta-edge.mjs` распространяются под этой лицензией без
изменений. Остальной код страницы (включая `studio-solids.js`, `mesh3d.js`,
`sculta-bridge.js`) — код лаборатории; он только вызывает движок и получает
от него файлы GLB. Исходники движка доступны по ссылке выше.

Список изменений не вносился. Способ сборки: `sculta-3d/wasm/sculta.wasm` и
`sculta-3d/lib/edge.mjs` из пакета `sculta-3d@0.5.1` переименованы в
`sculta.wasm` и `sculta-edge.mjs`.

## Проверка

```bash
npm i sculta-3d          # один раз, в любом месте
node sculta/verify.mjs   # из папки flipbook/
```

Скрипт собирает каждое тело при крайних значениях ползунков и падает с
ошибкой, если тело не собралось или не замкнуто (`watertight`).
