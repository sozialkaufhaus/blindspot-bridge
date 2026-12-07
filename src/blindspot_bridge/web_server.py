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

from .bridge import (
    CACHE_DIR,
    export_blindspot_reports,
    extract_encode_region,
    run_bridge,
    score_bed_file,
)


class BridgeHandler(SimpleHTTPRequestHandler):
    def _send_json(self, payload: object, status: int = 200) -> None:
        body = json.dumps(payload, ensure_ascii=False).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def _send_text_download(self, path: str, filename: str, content_type: str) -> None:
        with open(path, "rb") as f:
            body = f.read()
        self.send_response(200)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Disposition", f'attachment; filename="{filename}"')
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self) -> None:
        parsed = urlparse(self.path)
        if parsed.path == "/":
            html_path = os.path.abspath(
                os.path.join(os.path.dirname(__file__), "..", "..", "blindspot_explorer.html")
            )
            if os.path.exists(html_path):
                with open(html_path, "rb") as hf:
                    body = hf.read()
                self.send_response(200)
                self.send_header("Content-Type", "text/html; charset=utf-8")
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                self.wfile.write(body)
                return
            self.path = "/blindspot_explorer.html"
            return super().do_GET()

        if parsed.path == "/health":
            return self._send_json({"status": "ok", "version": "0.2.0"})

        if parsed.path == "/api/genes":
            os.makedirs(CACHE_DIR, exist_ok=True)
            genes = sorted(
                f.replace("_blindspots.json", "")
                for f in os.listdir(CACHE_DIR)
                if f.endswith("_blindspots.json")
            )
            return self._send_json({"genes": genes})

        if parsed.path.startswith("/api/export/"):
            fname = os.path.basename(parsed.path.split("/api/export/", 1)[1])
            if not (fname.endswith(".tsv") or fname.endswith(".bed")):
                return self._send_json({"error": "Nur .tsv oder .bed"}, status=400)
            base_name = fname[:-4]
            ext = fname[-4:]
            target_path = os.path.join(CACHE_DIR, f"{base_name}_blindspots{ext}")
            json_path = os.path.join(CACHE_DIR, f"{base_name}_blindspots.json")
            if not os.path.exists(target_path) and os.path.exists(json_path):
                with open(json_path, "r", encoding="utf-8") as jf:
                    export_blindspot_reports(json.load(jf), base_name)
            if not os.path.exists(target_path):
                return self._send_json({"error": f"Export nicht gefunden für {base_name}"}, status=404)
            return self._send_text_download(target_path, f"{base_name}_blindspots{ext}", "text/tab-separated-values; charset=utf-8")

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
        length = int(self.headers.get("Content-Length", "0"))
        raw = self.rfile.read(length).decode("utf-8") if length > 0 else "{}"
        try:
            data = json.loads(raw)
            if parsed.path == "/api/scan":
                gene = str(data.get("gene", "")).strip().upper()
                if not gene or not gene.isalnum():
                    return self._send_json({"error": "Ungültiges Gen-Symbol"}, status=400)
                results = run_bridge(gene)
                return self._send_json({"gene": gene, "results": results})
            if parsed.path == "/api/region":
                region = str(data.get("region", "")).strip()
                genome = str(data.get("genome", "hg38")).strip() or "hg38"
                if ":" not in region or "-" not in region:
                    return self._send_json({"error": "Ungültige Region (Format: chr8:79254007-79386806)"}, status=400)
                payload = extract_encode_region(region, genome=genome)
                return self._send_json(payload)
            if parsed.path == "/api/bed":
                bed_text = str(data.get("bed_text", "")).strip()
                label = str(data.get("label", "WEB_BED")).strip().upper() or "WEB_BED"
                genome = str(data.get("genome", "hg38")).strip() or "hg38"
                if not bed_text:
                    return self._send_json({"error": "Leere BED-Eingabe"}, status=400)
                os.makedirs(CACHE_DIR, exist_ok=True)
                tmp_bed = os.path.join(CACHE_DIR, f"{label}_upload.bed")
                with open(tmp_bed, "w", encoding="utf-8") as bf:
                    bf.write(bed_text + "\n")
                results = score_bed_file(tmp_bed, label=label, genome=genome)
                return self._send_json({"gene": label, "results": results})
        except Exception as exc:
            return self._send_json({"error": str(exc)}, status=500)
        return self._send_json({"error": "Not found"}, status=404)


def main() -> None:
    host = os.environ.get("BLINDSPOT_HOST", "127.0.0.1")
    port = int(os.environ.get("PORT", os.environ.get("BLINDSPOT_PORT", "8766")))
    server = ThreadingHTTPServer((host, port), BridgeHandler)
    print(f"Blindspot-Explorer läuft unter http://{host}:{port}")
    server.serve_forever()


if __name__ == "__main__":
    main()
