"""Download one assembly FASTA using a Pathogenwatch genome ID."""

import argparse
import gzip
import os
import sys
import zlib
from getpass import getpass
from pathlib import Path
from tempfile import NamedTemporaryFile

import requests


def main(argv=None):
    """Ask Pathogenwatch for the assembly link, then save the FASTA locally."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("genome_id", help="Pathogenwatch genome ID")
    args = parser.parse_args(argv)
    genome_id = args.genome_id
    if not genome_id.isascii() or not genome_id.isalnum():
        parser.error("Enter just the Pathogenwatch genome ID.")

    # Save the file beside this command's working files as <genome ID>.fasta.
    output = Path(f"{genome_id}.fasta")
    if output.exists() or output.is_symlink():
        print(f"Already downloaded: {output}")
        return 0

    # Use your own API key. The terminal hides it when you type.
    key = os.environ.get("PATHOGENWATCH_API_KEY") or getpass("Pathogenwatch API key: ")
    if not key.strip():
        parser.error("Enter your Pathogenwatch API key.")

    temporary = None
    try:
        # Ask Pathogenwatch where the assembly is stored.
        reply = requests.get(
            f"https://pathogen.watch/api/genomes/download/{genome_id}",
            headers={"X-API-Key": key.strip()},
            allow_redirects=False,
            timeout=30,
        )
        link = reply.headers.get("Location", "")
        if reply.status_code != 302 or not link.startswith("https://"):
            print(f"No download link (HTTP {reply.status_code}). Check the ID, key and access.", file=sys.stderr)
            return 1

        # Download from the temporary link without sending your API key.
        download = requests.get(link, allow_redirects=False, timeout=120)
        if download.status_code != 200:
            print(f"Download failed (HTTP {download.status_code}).", file=sys.stderr)
            return 1
        fasta = download.content
        if fasta.startswith(b"\x1f\x8b"):
            fasta = gzip.decompress(fasta)
        header, _, sequence = fasta.partition(b"\n")
        if not header.startswith(b">") or not sequence.strip():
            print("The downloaded file is not FASTA.", file=sys.stderr)
            return 1

        # Finish writing before naming the FASTA, so it can be safely reused.
        with NamedTemporaryFile(dir=output.parent, delete=False) as handle:
            temporary = Path(handle.name)
            handle.write(fasta)
        os.link(temporary, output)
    except FileExistsError:
        print(f"Already downloaded: {output}")
        return 0
    except (requests.RequestException, OSError, EOFError, ValueError, zlib.error) as error:
        print(f"Download failed ({type(error).__name__}).", file=sys.stderr)
        return 1
    finally:
        if temporary:
            temporary.unlink(missing_ok=True)

    print(f"Saved: {output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
