# Download FASTA files from Pathogenwatch

Give the script a **Pathogenwatch collection URL** and your **Pathogenwatch API key**. It saves one assembly FASTA per genome in an `assemblies/` folder.

## Install once

Requires Python 3.10 or later and Git. On macOS or Linux, run:

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install "git+https://github.com/happykhan/pathogenwatch-fasta.git"
```

## Run

Copy the URL from your collection and replace the example below.

```sh
pw-fasta 'https://pathogen.watch/collections/jX5cwsoyJ1KDquMqssUzAD-ellington-et-al-2015'
```

Enter your key when prompted. The terminal hides the key as you type. Open `assemblies/` to find your files. If a download fails, run the same command again. It skips files already present.

Add `-o my-folder` to choose a different output folder. For a batch job, set `PATHOGENWATCH_API_KEY` using your job's secret manager.

## Read the script

[Open the Python file](pathogenwatch_fasta.py). Read the numbered comments in `main()` from top to bottom. They walk through reading the link, listing the genomes, downloading each assembly and writing the FASTA file.
