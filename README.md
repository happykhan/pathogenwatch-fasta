# Download FASTA files from Pathogenwatch

You'll need Python 3.10 or newer, your Pathogenwatch API key and a link to your collection.

## 1. Install

On macOS or Linux, open a terminal and run:

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install "git+https://github.com/happykhan/pathogenwatch-fasta.git"
```

## 2. Download your collection

Copy the URL of your collection from Pathogenwatch and use it in place of the example URL below.

```sh
pw-fasta fetch --collection 'https://pathogen.watch/collections/jX5cwsoyJ1KDquMqssUzAD-ellington-et-al-2015'
```

Enter your API key when prompted. The terminal hides it as you type. Look in the `assemblies/` folder for one `.fasta` file per genome. If a download fails, rerun the same command. It skips files you already have.

## Download specific genomes

Replace `GENOME_ID` with a Pathogenwatch genome ID. For a list, put one ID per line in a text file.

```sh
pw-fasta fetch GENOME_ID
pw-fasta fetch --ids-file genome-ids.txt
```

To get IDs from a public search, run the example below for the first five *Klebsiella pneumoniae* ST147 matches. Then use the `--ids-file` command above.

```sh
pw-fasta search --organism-id 573 --st 147 --ids-only > genome-ids.txt
```

Use `pw-fasta fetch --help` to see the options. For a batch job, set `PATHOGENWATCH_API_KEY` through your shell or job's secret manager so the command can run without a prompt.
