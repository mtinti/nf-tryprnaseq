#!/usr/bin/env python3
"""Minimal local HTTP/FTP fixture server for offline remote-staging tests."""
from __future__ import annotations

import argparse
import functools
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description="Serve test FASTQ fixtures over HTTP.")
    parser.add_argument("--dir", default="reads", help="Directory to serve")
    parser.add_argument("--port", type=int, default=18080, help="Port to bind on 127.0.0.1")
    args = parser.parse_args()

    serve_dir = Path(args.dir).resolve()
    handler = functools.partial(SimpleHTTPRequestHandler, directory=str(serve_dir))
    server = ThreadingHTTPServer(("127.0.0.1", args.port), handler)
    print(f"Serving {serve_dir} at http://127.0.0.1:{args.port}/", flush=True)
    server.serve_forever()


if __name__ == "__main__":
    main()
