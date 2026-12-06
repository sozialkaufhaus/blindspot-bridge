"""Lokaler Web-Server + API für den Blindspot-Explorer (blindspot_explorer.html).

Startet auf Port 8766 und stellt bereit:
- GET  /                     -> blindspot_explorer.html
- GET  /api/genes            -> Liste aller bereits gescannten Gene aus bridge_cache/
- GET  /api/results/<gene>   -> JSON-Ergebnisse eines Gens
- POST /api/scan             -> Startet blindspot_bridge.run_bridge(gene) live
"""

from __future__ import annotations

import json
import os
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import urlparse

from blindspot_bridge import CACHE_DIR, run_bridge


class BridgeHandler(SimpleHTTPRequestHandler):
    def _send_json(self, payload: object, status: int = 200) -> None:
        body = json.dumps(payload, ensure_ascii=False).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self) -> None:
        parsed = urlparse(self.path)
        if parsed.path == "/":
            self.path = "/blindspot_explorer.html"
            return super().do_GET()

        if parsed.path == "/api/genes":
            os.makedirs(CACHE_DIR, exist_ok=True)
            genes = sorted(
                f.replace("_blindspots.json", "")
                for f in os.listdir(CACHE_DIR)
                if f.endswith("_blindspots.json")
            )
            return self._send_json({"genes": genes})

        if parsed.path.startswith("/api/results/"):
            gene = parsed.path.split("/api/results/", 1)[1].strip().upper()
            path = os.path.join(CACHE_DIR, f"{gene}_blindspots.json")
            if not os.path.exists(path):
                return self._send_json({"error": f"Keine Ergebnisse für {gene}"}, status=404)
            with open(path, "r", encoding="utf-8") as f:
                return self._send_json({"gene": gene, "results": json.load(f)})

        return super().do_GET()

    def do_POST(self) -> None:
        parsed = urlparse(self.path)
        if parsed.path == "/api/scan":
            length = int(self.headers.get("Content-Length", "0"))
            raw = self.rfile.read(length).decode("utf-8")
            try:
                data = json.loads(raw)
                gene = str(data.get("gene", "")).strip().upper()
                if not gene or not gene.isalnum():
                    return self._send_json({"error": "Ungültiges Gen-Symbol"}, status=400)
                results = run_bridge(gene)
                return self._send_json({"gene": gene, "results": results})
            except Exception as exc:
                return self._send_json({"error": str(exc)}, status=500)
        return self._send_json({"error": "Not found"}, status=404)


def main() -> None:
    server = ThreadingHTTPServer(("127.0.0.1", 8766), BridgeHandler)
    print("Blindspot-Explorer läuft unter http://localhost:8766")
    server.serve_forever()


if __name__ == "__main__":
    main()
