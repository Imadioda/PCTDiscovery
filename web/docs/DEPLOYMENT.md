# Deployment and rollback
1. Inspect provenance and the phase-0 release notes; confirm author approval and the permitted scope for the exports. The application does not send expression values to a server.
2. Build from web/ with npm ci, npm test and npm run build. In CI run the Playwright suite on the production preview. Static host: publish only web/dist, never the entire repo or the raw archives. The ZIP also contains a prebuilt dist.
3. Any static HTTPS host serving index.html, JS, CSS and JSON with normal MIME types works. For a Pages-style project subpath keep the trailing slash. Vite uses relative asset paths and fragment routes; refresh/deep links require no rewrite. No secrets, backend or paid API required. Enable gzip/Brotli if available.
4. Smoke-test overview, the #atlas route, cohort filter, 3D/2D/table, one contrast, a normal test sample and both graph layers. Confirm manifest version and file hashes.
5. Roll back by redeploying the entire previous immutable build. Never replace just one projection or sample table. No public deployment has been performed by this delivery.
