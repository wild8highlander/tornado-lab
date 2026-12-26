# The storm plate (optional)

The console paints its storm ceiling procedurally: a fractal noise field
shaped into an anvil, a trunk and a shelf base, then lit from the upper left
so the billows read as volume (`src/visuals/storm.ts`). No asset is
required — the layer works out of the box.

To use a photographic sky instead, drop a wide storm photograph here as
`plate.jpg` (JPEG, at least 1600 px wide, roughly 16:9). The layer then takes
the sky part of the frame as its ceiling, dissolved towards the bottom, and
keeps the procedural lightning, rain and horizon on top of it.

The file is optional and not committed: if the request fails, the layer falls
back to the procedural ceiling.
