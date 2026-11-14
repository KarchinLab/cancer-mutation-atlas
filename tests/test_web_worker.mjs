import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import test from "node:test";

// Import as an ES module without requiring a package.json for the Worker.
const source = await readFile(new URL("../web/worker/index.js", import.meta.url), "utf8");
const { default: worker } = await import(`data:text/javascript;base64,${Buffer.from(source).toString("base64")}`);

for (const [path, type] of [
  ["sitemap.xml", "application/xml; charset=utf-8"],
  ["robots.txt", "text/plain; charset=utf-8"],
]) {
  for (const method of ["GET", "HEAD"]) {
    test(`${method} /${path} serves the root R2 object with a short cache`, async () => {
      globalThis.caches = { default: {
        match: async () => undefined,
        put: async () => {},
      } };
      const env = { BUCKET: { get: async (key) => {
        assert.equal(key, path);
        return {
          body: "fixture",
          httpEtag: '"fixture"',
          writeHttpMetadata: () => {},
        };
      } } };
      const response = await worker.fetch(
        new Request(`https://cancermutationatlas.org/${path}`, { method }),
        env, { waitUntil: () => {} },
      );
      assert.equal(response.status, 200);
      assert.equal(response.headers.get("content-type"), type);
      assert.equal(response.headers.get("cache-control"), "public, max-age=300");
      assert.equal(await response.text(), method === "HEAD" ? "" : "fixture");
    });
  }
}
