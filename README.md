# Pathogenwatch FASTA downloader

A small command-line tool for downloading assembly FASTA files from Pathogenwatch. Start with a genome ID, a collection URL, or an organism and MLST sequence type.

## Install

Requires Python 3.10 or later.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install "git+https://github.com/happykhan/pathogenwatch-fasta.git"
pw-fasta --help
```

## Find genomes and download assemblies

### From a collection

Pass the URL from your browser's address bar or its collection ID.

```sh
pw-fasta collection 'https://pathogen.watch/collections/jX5cwsoyJ1KDquMqssUzAD-ellington-et-al-2015' --ids-only > genome-ids.txt
pw-fasta fetch --ids-file genome-ids.txt --outdir assemblies
```

### From a public MLST search

This example lists five *Klebsiella pneumoniae* ST147 records. Change the organism ID, ST and limit for your search. Omit `--ids-only` to see the names next to the IDs.

```sh
pw-fasta search --organism-id 573 --st 147 --limit 5 --ids-only > genome-ids.txt
pw-fasta fetch --ids-file genome-ids.txt --outdir assemblies
```

If you already have a Pathogenwatch genome UUID, pass it directly to `pw-fasta fetch`. The CLI uses Pathogenwatch genome IDs in its filenames, rather than sample names or INSDC accessions.

## API key and output

Public searches and public collection listings work without a key. Assembly downloads require your own Pathogenwatch API key. `pw-fasta fetch` prompts for it in an interactive terminal. For scripts or to list a collection that requires authentication, set the `PATHOGENWATCH_API_KEY` environment variable through your shell or job's secret manager. Use a key with access to the records you want to download.

Each successful download produces one uncompressed `<genome-ID>.fasta` file. Existing files are skipped. Failed downloads are reported individually and return a nonzero exit status, so you can fix the problem and rerun the same command.

[Pathogenwatch API documentation](https://pathogen.watch/docs/api)
