const PIXEL_SCALE = 3;
const offsets = [[0, 0], [1, 0], [-1, 0], [0, 1], [0, -1]];

async function raster(svg, width, height, keep) {
    const copy = svg.cloneNode(true);
    if (keep) for (const shape of copy.querySelectorAll("g > *")) {
        if (!keep(shape)) shape.remove();
    }
    const markup = new XMLSerializer().serializeToString(copy);
    const image = new Image(width, height);
    image.src = `data:image/svg+xml,${encodeURIComponent(markup)}`;
    await image.decode();
    const canvas = document.createElement("canvas");
    canvas.width = width;
    canvas.height = height;
    const ctx = canvas.getContext("2d");
    ctx.fillStyle = "white";
    ctx.fillRect(0, 0, width, height);
    ctx.drawImage(image, 0, 0, width, height);
    return ctx.getImageData(0, 0, width, height).data;
}

const distance = (a, b, index) => Math.hypot(a[index] - b[index], a[index + 1] - b[index + 1], a[index + 2] - b[index + 2]);
const whiteDistance = (a, i) => Math.hypot(255 - a[i], 255 - a[i + 1], 255 - a[i + 2]);

function traceRings(ring, width, height, isRecoverable) {
    const step = PIXEL_SCALE;
    let expected = 0, visible = 0, geometric = 0;
    for (const [i, start] of ring.entries()) {
        const end = ring[(i + 1) % ring.length];
        const x = start[0] * width / 700, y = start[1] * height / 520;
        const dx = end[0] * width / 700 - x, dy = end[1] * height / 520 - y;
        const length = Math.hypot(dx, dy);
        const count = Math.max(1, Math.ceil(length / step));
        for (let j = 0; j < count; j++) {
            const fraction = (j + .5) / count;
            const u = Math.floor(x + fraction * dx), v = Math.floor(y + fraction * dy);
            if (u < 2 || u >= width - 2 || v < 2 || v >= height - 2) continue;
            geometric += length / count;
            const recovery = isRecoverable(offsets.map(([a, b]) => 4 * ((v + b) * width + u + a)));
            if (recovery !== null) expected += length / count;
            if (recovery) visible += length / count;
        }
    }
    const inches = length => Number((length / (96 * PIXEL_SCALE)).toFixed(4));
    return { geometric_length_in: inches(geometric), marked_length_in: inches(expected), visible_length_in: inches(visible),
        recoverable_fraction: expected > 0 ? Number((visible / expected).toFixed(4)) : null };
}

/** A raster contrast proxy at the actual CSS print size, sampled every 1/96 inch. */
export async function printVisibility(svg, rings) {
    const { width: cssWidth, height: cssHeight } = svg.getBoundingClientRect();
    const width = Math.round(cssWidth * PIXEL_SCALE), height = Math.round(cssHeight * PIXEL_SCALE);
    const actual = await raster(svg, width, height);
    const targets = await Promise.all(rings.map(async (ring, index) => {
        const hasTarget = node => node.getAttribute("data-target") === String(index);
        const [isolated, removed] = await Promise.all([
            raster(svg, width, height, hasTarget),
            raster(svg, width, height, node => !hasTarget(node)),
        ]);
        return traceRings(ring, width, height, indices => {
            const i = indices.reduce((best, candidate) => whiteDistance(isolated, candidate) > whiteDistance(isolated, best) ? candidate : best);
            const expected = whiteDistance(isolated, i);
            if (expected < 100) return null; // excludes deliberately unmarked dash gaps
            return distance(actual, removed, i) >= Math.max(35, .24 * expected) && distance(actual, isolated, i) < 100;
        });
    }));
    return { cssWidth, cssHeight, sample_dpi: 96, raster_dpi: 288, targets };
}
