"""Find Pathogenwatch genome IDs and download their assemblies."""

import argparse
import gzip
import os
import re
import sys
import zlib
from getpass import getpass
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.parse import urlsplit

import requests

BASE_URL = "https://pathogen.watch"
ID_PATTERN = re.compile(r"[A-Za-z0-9]+")
SEQUENCE = re.compile(rb"[ACGTRYSWKMBDHVNUacgtryswkmbdhvnu.*-]+")


class PathogenwatchError(Exception):
    """An error safe to print without exposing a key or signed URL."""


def genome_id(value):
    if not ID_PATTERN.fullmatch(value):
        raise ValueError("Genome IDs must contain only letters and digits.")
    return value


def collection_id(value):
    if ID_PATTERN.fullmatch(value):
        return value
    url = urlsplit(value)
    match = re.fullmatch(r"/collections?/([A-Za-z0-9]+)(?:-[^/]*)?/?", url.path)
    if url.scheme == "https" and url.netloc in {"pathogen.watch", "next.pathogen.watch"} and match:
        return match[1]
    raise ValueError("Use a Pathogenwatch collection ID or collection URL.")


def request(method, url, operation, *, timeout=30, expected=200, **kwargs):
    try:
        response = requests.request(method, url, timeout=timeout, allow_redirects=False, **kwargs)
    except requests.RequestException as exc:
        raise PathogenwatchError(f"{operation} failed ({type(exc).__name__}).") from None
    if response.status_code != expected:
        hint = " Check your API key and access to the record." if response.status_code in (401, 403) else ""
        raise PathogenwatchError(f"{operation} returned HTTP {response.status_code}.{hint}")
    return response


def api_json(method, path, key=None, **kwargs):
    headers = {"X-API-Key": key} if key else {}
    response = request(method, BASE_URL + path, path, headers=headers, **kwargs)
    try:
        result = response.json()
    except ValueError:
        raise PathogenwatchError(f"{path} returned invalid JSON.") from None
    if not isinstance(result, dict):
        raise PathogenwatchError(f"{path} returned an unexpected response.")
    return result


# Finding genome IDs

def records(page):
    rows = page.get("genomes")
    if not isinstance(rows, list):
        raise PathogenwatchError("The API response did not contain a genome list.")
    for row in rows:
        if not isinstance(row, dict) or not isinstance(row.get("uuid"), str):
            raise PathogenwatchError("A genome in the API response was missing its ID.")
        genome_id(row["uuid"])
    return rows


def search(organism, st, limit):
    query = {"organismId": organism, "mlst": [st]}
    params = {"sort": "id"}
    genomes = {}
    cursors = set()
    while len(genomes) < limit:
        params["limit"] = min(100, limit - len(genomes))
        page = api_json("POST", "/api/search/genomes", params=params, json=query)
        rows = records(page)
        if not rows:
            break
        genomes.update((row["uuid"], row) for row in rows)
        meta = page.get("meta") or {}
        if len(genomes) >= limit or len(genomes) == meta.get("count"):
            break
        cursor = meta.get("endCursor")
        if not cursor or cursor in cursors:
            raise PathogenwatchError("Search pagination stalled.")
        cursors.add(cursor)
        params["after"] = cursor
    return list(genomes.values())[:limit]


def collection(uuid, key):
    details = api_json("GET", "/api/collections/details", key, params={"uuid": uuid})
    size = details.get("size")
    if details.get("uuid") != uuid or type(size) is not int or size < 0:
        raise PathogenwatchError("Collection details did not match the requested ID.")

    genomes = {}
    for number in range(1, size + 2):
        params = {"uuid": uuid, "page": number}
        page = api_json("GET", "/api/collections/genomes", key, params=params)
        rows = records(page)
        for row in rows:
            if row["uuid"] in genomes:
                raise PathogenwatchError("Collection pagination repeated a genome ID.")
            genomes[row["uuid"]] = row
        if page.get("hasMore") is False and len(genomes) == size:
            return list(genomes.values())
        if page.get("hasMore") is not True or not rows:
            break
    raise PathogenwatchError("Collection membership did not match its reported size.")


# Downloading assemblies

def validate_fasta(data):
    if data.startswith(b"\x1f\x8b"):
        try:
            data = gzip.decompress(data)
        except (OSError, EOFError, zlib.error):
            raise PathogenwatchError("Downloaded file contains invalid gzip data.") from None
    header = False
    sequence = False
    for line in data.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(b">") and line[1:].strip() and (not header or sequence):
            header, sequence = True, False
        elif header and SEQUENCE.fullmatch(line):
            sequence = True
        else:
            raise PathogenwatchError("Downloaded file is not nucleotide FASTA.")
    if not sequence:
        raise PathogenwatchError("Downloaded FASTA is missing a sequence.")
    return data


def download(uuid, key):
    response = request(
        "GET", f"{BASE_URL}/api/genomes/download/{uuid}", "Pathogenwatch assembly request",
        expected=302, headers={"X-API-Key": key},
    )
    url = response.headers.get("Location", "")
    try:
        parsed = urlsplit(url)
        valid = parsed.scheme == "https" and parsed.hostname and not parsed.username and not parsed.password
    except ValueError:
        valid = False
    if not valid:
        raise PathogenwatchError("Pathogenwatch did not return an HTTPS download URL.")
    # Make a fresh request without the API key.
    return validate_fasta(request("GET", url, "Assembly storage download", timeout=120).content)


def save_assembly(destination, data):
    with NamedTemporaryFile(dir=destination.parent, prefix=".pw-fasta-", delete=False) as handle:
        temporary = Path(handle.name)
        try:
            handle.write(data)
            handle.close()
            # Publish a complete file atomically and preserve existing output.
            os.link(temporary, destination)
        finally:
            temporary.unlink(missing_ok=True)


def read_ids(args):
    values = list(args.ids)
    if args.ids_file:
        text = sys.stdin.read() if args.ids_file == "-" else Path(args.ids_file).read_text()
        values.extend(line.strip() for line in text.splitlines() if line.strip())
    if not values:
        raise ValueError("Supply a genome ID, --ids-file, or --collection.")
    return list(dict.fromkeys(genome_id(value) for value in values))


def require_key(key):
    if not key and sys.stdin.isatty() and sys.stderr.isatty():
        key = getpass("Pathogenwatch API key: ").strip()
    if not key:
        raise ValueError("Set PATHOGENWATCH_API_KEY or run interactively to enter your key.")
    return key


def fetch(args, key):
    if args.from_collection:
        if args.ids or args.ids_file:
            raise ValueError("Use --collection by itself, without genome IDs or --ids-file.")
        uuid = collection_id(args.from_collection)
        key = require_key(key)
        ids = [row["uuid"] for row in collection(uuid, key)]
    else:
        ids = read_ids(args)

    args.outdir.mkdir(parents=True, exist_ok=True)
    pending = []
    for uuid in ids:
        destination = args.outdir / f"{uuid}.fasta"
        if destination.exists() or destination.is_symlink():
            print(f"Skipped existing file: {destination}", file=sys.stderr)
        else:
            pending.append((uuid, destination))
    if not pending:
        return 0

    key = require_key(key)
    failed = False
    for uuid, destination in pending:
        try:
            save_assembly(destination, download(uuid, key))
        except FileExistsError:
            print(f"Skipped existing file: {destination}", file=sys.stderr)
        except (PathogenwatchError, OSError) as exc:
            print(f"{uuid}: {exc}", file=sys.stderr)
            failed = True
        else:
            print(f"Saved {destination}", file=sys.stderr)
    return int(failed)


# Command-line interface

def parser():
    root = argparse.ArgumentParser(prog="pw-fasta", description=__doc__)
    commands = root.add_subparsers(dest="command", required=True)

    find = commands.add_parser("search", help="Find public genomes by organism and MLST ST")
    find.add_argument("--organism-id", required=True, help="Pathogenwatch organism ID")
    find.add_argument("--st", required=True, help="MLST sequence type")
    find.add_argument("--limit", type=int, default=5, help="Maximum records to list (default: 5)")
    find.add_argument("--ids-only", action="store_true", help="Print one genome ID per line")

    members = commands.add_parser("collection", help="List genome IDs in a collection")
    members.add_argument("collection", help="Collection ID or Pathogenwatch collection URL")
    members.add_argument("--ids-only", action="store_true", help="Print one genome ID per line")

    get = commands.add_parser("fetch", help="Download FASTA files from a collection or genome IDs")
    get.add_argument("ids", nargs="*", metavar="GENOME_ID")
    get.add_argument("--collection", dest="from_collection", help="Pathogenwatch collection URL or ID")
    get.add_argument("--ids-file", help="File with one ID per line, or - to read standard input")
    get.add_argument("-o", "--outdir", type=Path, default=Path("assemblies"), help="Output directory (default: assemblies)")
    return root


def main(argv=None):
    cli = parser()
    args = cli.parse_args(argv)
    key = os.environ.get("PATHOGENWATCH_API_KEY", "").strip()
    try:
        if args.command == "fetch":
            return fetch(args, key)
        if args.command == "search":
            if args.limit < 1:
                cli.error("--limit must be at least 1")
            rows = search(args.organism_id, args.st, args.limit)
        else:
            rows = collection(collection_id(args.collection), key)
        if not args.ids_only:
            print("genome_id\tname")
        for row in rows:
            name = " ".join(str(row.get("name") or "").split())
            print(row["uuid"] if args.ids_only else f"{row['uuid']}\t{name}")
        if not rows:
            print("No genomes found.", file=sys.stderr)
        return 0
    except (PathogenwatchError, OSError, ValueError, EOFError) as exc:
        print(f"pw-fasta: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
