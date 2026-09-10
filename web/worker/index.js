/**
 * CMA web — routing Worker for the R2-hosted locus browser.
 *
 * Serves one R2 bucket (binding: BUCKET) as a versioned static site:
 *
 *   GET /versions.json        → the manifest (short cache; the only mutable asset)
 *   GET /                     → latest version's page, rewritten at the edge (URL-stable)
 *   GET /version/<id>/        → that version's locus_browser.html
 *   GET /version/<id>/<path>  → immutable versioned assets (data/, provenance.json)
 *
 * CDN behavior: responses are stored in Cloudflare's edge cache under their
 * public URL with the Cache-Control set here; R2 is hit only on cache miss.
 *
 * Publishing flow lives in docs/web-deployment.md. All /version/* content is
 * immutable — publish = upload objects + one atomic versions.json PUT.
 */

const IMMUTABLE_CACHE = "public, max-age=31536000, immutable";
const MANIFEST_CACHE = "public, max-age=300";

const CONTENT_TYPES = {
  html: "text/html; charset=utf-8",
  json: "application/json",
  svg: "image/svg+xml",
  png: "image/png",
  ico: "image/x-icon",
  txt: "text/plain; charset=utf-8",
};

function contentTypeOf(pathname) {
  const ext = pathname.slice(pathname.lastIndexOf(".") + 1).toLowerCase();
  return CONTENT_TYPES[ext] || "application/octet-stream";
}

function notFound(url, message) {
  return new Response(
    JSON.stringify({ error: message || "not found", path: url.pathname }),
    {
      status: 404,
      headers: {
        "content-type": "application/json",
        "cache-control": "no-store",
      },
    },
  );
}

/**
 * Serve an R2 object under the request's public URL, with edge caching.
 * `cacheControl` selects the immutable-asset vs manifest policy.
 */
async function serveObject(request, env, ctx, key, url, cacheControl) {
  const isHead = request.method === "HEAD";
  const cacheKey = new Request(url.href, { method: "GET" });
  const cache = caches.default;

  if (!isHead) {
    const hit = await cache.match(cacheKey);
    if (hit) return hit;
  }

  const object = await env.BUCKET.get(key);
  if (object === null) return notFound(url);

  const headers = new Headers();
  object.writeHttpMetadata(headers);
  headers.set("content-type", contentTypeOf(key));
  headers.set("cache-control", cacheControl);
  headers.set("etag", object.httpEtag);

  const response = new Response(isHead ? null : object.body, {
    status: 200,
    headers,
  });

  if (!isHead) {
    // cache.put consumes the body; re-read for large objects instead:
    ctx.waitUntil(cache.put(cacheKey, response.clone()));
  }
  return response;
}

/** Serve a versioned asset path. Returns null if `pathname` is out of scope. */
function assetKey(pathname) {
  // everything outside /version/<id>/... is either handled explicitly or 404
  const m = pathname.match(/^\/version\/([^/]+)(\/.*)?$/);
  if (!m) return null;
  const id = m[1];
  const rest = m[2] || "/";
  if (!/^[A-Za-z0-9][A-Za-z0-9.\-]*$/.test(id)) return null; // version id charset
  const key = rest === "/" ? `version/${id}/locus_browser.html` : `version/${id}${rest}`;
  return key;
}

export default {
  async fetch(request, env, ctx) {
    const url = new URL(request.url);
    if (request.method !== "GET" && request.method !== "HEAD") {
      return new Response("method not allowed", { status: 405 });
    }

    let pathname;
    try {
      pathname = decodeURIComponent(url.pathname);
    } catch {
      return notFound(url);
    }
    if (pathname.includes("..") || pathname.includes("//")) return notFound(url);

    // the mutable manifest
    if (pathname === "/versions.json") {
      return serveObject(request, env, ctx, "versions.json", url, MANIFEST_CACHE);
    }

    // site root → latest version's page, same URL (edge rewrite, not a redirect)
    if (pathname === "/") {
      const manifestObject = await env.BUCKET.get("versions.json");
      if (manifestObject === null) return notFound(url, "no versions published");
      const manifest = await manifestObject.json();
      if (!manifest.latest) return notFound(url, "manifest has no latest version");
      const key = `version/${manifest.latest}/locus_browser.html`;
      // keep caching keyed on the original "/" URL
      return serveObject(request, env, ctx, key, url, IMMUTABLE_CACHE);
    }

    // bare /version/<id> or /version/<id>/ → that version's page
    const dir = pathname.match(/^\/version\/([^/]+)\/?$/);
    if (dir) pathname = `/version/${dir[1]}/locus_browser.html`;

    const key = assetKey(pathname);
    if (key === null) return notFound(url);
    return serveObject(request, env, ctx, key, url, IMMUTABLE_CACHE);
  },
};
