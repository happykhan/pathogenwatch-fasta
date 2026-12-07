"""Save one assembly FASTA per genome in a Pathogenwatch collection."""

import argparse
import gzip
import os
import sys
import zlib
from getpass import getpass
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.parse import urlsplit

import requests


def main(argv=None):
    """List the collection's genomes, then download each assembly."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collection", help="Pathogenwatch collection URL or ID")
    parser.add_argument("-o", "--outdir", type=Path, default=Path("assemblies"))
    args = parser.parse_args(argv)

    # 1. The ID is the part of the link before the collection name.
    collection_id = args.collection
    if "/" in collection_id:
        link = urlsplit(collection_id)
        page = link.path.strip("/").split("/")
        if (
            link.hostname not in {"pathogen.watch", "next.pathogen.watch"}
            or len(page) != 2
            or page[0] not in {"collection", "collections"}
        ):
            parser.error("Paste a Pathogenwatch collection URL or ID.")
        collection_id = page[1].split("-", 1)[0]
    if not collection_id.isascii() or not collection_id.isalnum():
        parser.error("Paste a Pathogenwatch collection URL or ID.")

    # 2. Use your own API key. The prompt hides it as you type.
    key = os.environ.get("PATHOGENWATCH_API_KEY")
    if not key and sys.stdin.isatty():
        key = getpass("Pathogenwatch API key: ").strip()
    if not key:
        parser.error("Set PATHOGENWATCH_API_KEY or run in a terminal to enter your key.")

    api = "https://pathogen.watch/api"
    options = {"headers": {"X-API-Key": key}, "timeout": 30, "allow_redirects": False}

    # 3. List the genome IDs. Large collections come back one page at a time.
    try:
        details = requests.get(f"{api}/collections/details", params={"uuid": collection_id}, **options)
        details.raise_for_status()
        size = details.json()["size"]
        genome_ids = []
        for page_number in range(1, size + 2):
            result = requests.get(f"{api}/collections/genomes",
                                  params={"uuid": collection_id, "page": page_number}, **options)
            result.raise_for_status()
            page = result.json()
            genome_ids.extend(genome["uuid"] for genome in page["genomes"])
            if not page["hasMore"]:
                break
        if page["hasMore"] or len(set(genome_ids)) != size or len(genome_ids) != size:
            raise ValueError(f"Pathogenwatch listed {len(set(genome_ids))} of {size} genomes. Try again.")
        args.outdir.mkdir(parents=True, exist_ok=True)
    except (requests.RequestException, ValueError, KeyError, TypeError, OSError) as error:
        print(f"Could not list the collection or create the output folder: {error}", file=sys.stderr)
        return 1

    # 4. For each genome, ask Pathogenwatch for its temporary download link.
    print(f"Found {len(genome_ids)} genomes. Output folder: {args.outdir}", file=sys.stderr)
    failed = False
    for genome_id in genome_ids:
        if not genome_id.isascii() or not genome_id.isalnum():
            print("Pathogenwatch returned an invalid genome ID.", file=sys.stderr)
            failed = True
            continue

        destination = args.outdir / f"{genome_id}.fasta"
        if destination.exists() or destination.is_symlink():
            print(f"Already downloaded: {destination}", file=sys.stderr)
            continue

        temporary = None
        try:
            redirect = requests.get(f"{api}/genomes/download/{genome_id}", **options)
            link = redirect.headers.get("Location", "")
            if redirect.status_code != 302 or not link.startswith("https://"):
                raise ValueError(f"No download link (HTTP {redirect.status_code}). Check your access.")

            # 5. Fetch the file from storage without sending your API key.
            response = requests.get(link, timeout=120, allow_redirects=False)
            if response.status_code != 200:
                raise ValueError(f"File storage returned HTTP {response.status_code}.")
            fasta = response.content
            if fasta.startswith(b"\x1f\x8b"):
                fasta = gzip.decompress(fasta)
            header, _, sequence = fasta.partition(b"\n")
            if not header.startswith(b">") or not sequence.strip():
                raise ValueError("The download is not nucleotide FASTA.")

            # 6. Finish writing before naming the file. A failed download
            # should leave no half-written FASTA for the next run to skip.
            with NamedTemporaryFile(dir=args.outdir, delete=False) as handle:
                temporary = Path(handle.name)
                handle.write(fasta)
            os.link(temporary, destination)
            print(f"Saved: {destination}", file=sys.stderr)
        except FileExistsError:
            print(f"Already downloaded: {destination}", file=sys.stderr)
        except ValueError as error:
            print(f"{genome_id}: {error}", file=sys.stderr)
            failed = True
        except (requests.RequestException, OSError, EOFError, zlib.error) as error:
            print(f"{genome_id}: download or write failed ({type(error).__name__}).", file=sys.stderr)
            failed = True
        finally:
            if temporary is not None:
                temporary.unlink(missing_ok=True)

    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
