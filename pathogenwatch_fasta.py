"""Download the assembly FASTA for each genome in a Pathogenwatch collection."""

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


def main(argv=None):
    """Read a collection URL or ID and save one FASTA file per genome.

    Pathogenwatch first lists the genomes, then provides a temporary download
    URL for each assembly. The API key stays with the Pathogenwatch requests.
    Return 0 if all files are present or 1 if any assembly could not be saved.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collection", help="Pathogenwatch collection URL or ID")
    parser.add_argument("-o", "--outdir", type=Path, default=Path("assemblies"),
                        help="Folder for the FASTA files (default: assemblies)")
    args = parser.parse_args(argv)

    # 1. Extract the collection ID. The words after the ID in a shared URL
    # are only the collection's display name.
    collection_id = args.collection
    if not re.fullmatch(r"[A-Za-z0-9]+", collection_id):
        url = urlsplit(args.collection)
        match = re.fullmatch(r"/collections?/([A-Za-z0-9]+)(?:-[^/]*)?/?", url.path)
        if url.scheme != "https" or url.netloc not in {"pathogen.watch", "next.pathogen.watch"} or not match:
            parser.error("Paste a Pathogenwatch collection URL or ID.")
        collection_id = match[1]

    # 2. Read the key from the environment or ask for it without echoing it.
    key = os.environ.get("PATHOGENWATCH_API_KEY", "").strip()
    if not key and sys.stdin.isatty():
        key = getpass("Pathogenwatch API key: ").strip()
    if not key:
        parser.error("Enter your API key at the prompt or set PATHOGENWATCH_API_KEY.")

    api = "https://pathogen.watch/api"
    headers = {"X-API-Key": key}

    # 3. List every genome in the collection before saving any files.
    # Compare the membership with the reported size to catch incomplete pages.
    try:
        details = requests.get(f"{api}/collections/details", params={"uuid": collection_id},
                               headers=headers, allow_redirects=False, timeout=30)
        if details.status_code != 200:
            raise ValueError(f"Collection details returned HTTP {details.status_code}. Check the URL and your access.")
        size = details.json()["size"]
        genomes = {}
        for page_number in range(1, size + 2):
            page = requests.get(f"{api}/collections/genomes",
                                params={"uuid": collection_id, "page": page_number},
                                headers=headers, allow_redirects=False, timeout=30)
            if page.status_code != 200:
                raise ValueError(f"Collection genomes returned HTTP {page.status_code}.")
            batch = page.json()
            for genome in batch["genomes"]:
                genome_id = genome["uuid"]
                if not re.fullmatch(r"[A-Za-z0-9]+", genome_id) or genome_id in genomes:
                    raise ValueError("The collection contains a duplicate or invalid genome ID.")
                genomes[genome_id] = None
            if batch["hasMore"] is False:
                break
        else:
            raise ValueError("Pathogenwatch kept returning more pages than expected.")
        if len(genomes) != size:
            raise ValueError(f"Pathogenwatch listed {len(genomes)} of {size} genomes. Try again.")
        args.outdir.mkdir(parents=True, exist_ok=True)
    except requests.RequestException as error:
        print(f"Could not list the collection ({type(error).__name__}).", file=sys.stderr)
        return 1
    except (KeyError, TypeError, ValueError, OSError) as error:
        print(f"Could not list the collection or create the output folder: {error}", file=sys.stderr)
        return 1

    print(f"Found {len(genomes)} genomes. Output folder: {args.outdir}", file=sys.stderr)
    failures = 0
    for genome_id in genomes:
        destination = args.outdir / f"{genome_id}.fasta"
        if destination.exists() or destination.is_symlink():
            print(f"Already downloaded: {destination}", file=sys.stderr)
            continue

        try:
            # 4. Ask Pathogenwatch where to get this assembly. A 302 response
            # contains the temporary link. Follow it ourselves, without the key.
            redirect = requests.get(f"{api}/genomes/download/{genome_id}", headers=headers,
                                    allow_redirects=False, timeout=30)
            if redirect.status_code != 302:
                raise ValueError(f"Pathogenwatch returned HTTP {redirect.status_code}.")
            link = redirect.headers.get("Location", "")
            parsed_link = urlsplit(link)
            if parsed_link.scheme != "https" or not parsed_link.hostname or parsed_link.username is not None:
                raise ValueError("Pathogenwatch did not provide a valid HTTPS download link.")
            response = requests.get(link, allow_redirects=False, timeout=120)
            if response.status_code != 200:
                raise ValueError(f"File storage returned HTTP {response.status_code}.")

            # 5. Decompress gzip if needed. Each FASTA entry should have a
            # header beginning with > and at least one line of sequence.
            fasta = response.content
            if fasta.startswith(b"\x1f\x8b"):
                fasta = gzip.decompress(fasta)
            entries = fasta.split(b"\n>")
            for entry in entries:
                header, newline, sequence = entry.partition(b"\n")
                bases = b"".join(sequence.split())
                if not newline or not header.lstrip(b">").strip() or not re.fullmatch(rb"[ACGTURYSWKMBDHVN.*-]+", bases, re.I):
                    raise ValueError("The downloaded file is not nucleotide FASTA.")
            if not fasta.startswith(b">"):
                raise ValueError("The downloaded file is missing a FASTA header.")

            # 6. Write a temporary file first, so a failed write leaves no
            # partial FASTA. Publish the finished file without replacing one
            # another run may have written in the meantime.
            temporary = None
            try:
                with NamedTemporaryFile(dir=args.outdir, delete=False) as handle:
                    temporary = Path(handle.name)
                    handle.write(fasta)
                os.link(temporary, destination)
            finally:
                if temporary is not None:
                    temporary.unlink(missing_ok=True)
            print(f"Saved: {destination}", file=sys.stderr)
        except FileExistsError:
            print(f"Already downloaded: {destination}", file=sys.stderr)
        except (requests.RequestException, OSError, EOFError, zlib.error) as error:
            print(f"{genome_id}: download or write failed ({type(error).__name__}).", file=sys.stderr)
            failures += 1
        except ValueError as error:
            print(f"{genome_id}: {error}", file=sys.stderr)
            failures += 1

    return int(failures > 0)


if __name__ == "__main__":
    sys.exit(main())
