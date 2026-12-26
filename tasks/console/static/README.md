# lab/static/ — zero-dependency browser UI

Static assets served by `../app.py` at `http://localhost:8000/`. The UI uses no
CDN, framework or build step; it talks to the same-origin API of `app.py`.

| File | Role |
|---|---|
| `index.html` | Page structure: branch and control forms, metric cards, field canvas |
| `styles.css` | Layout and theme |
| `app.js` | API client, field/tracer rendering, controls and CSV export |

Start the server from `lab/`:

```bash
python app.py --host 0.0.0.0 --port 8000
```

The API routes used by the UI are documented in [`../README.md`](../README.md)
(section "HTTP API"). The richer cinematic console is a separate package in
[`../../app/`](../../app/README.md).
