# Download FASTA files from Pathogenwatch

Choose the script that matches what you have. Each script works on its own and asks for your Pathogenwatch API key when you run it.

## Set up once

Open a script below and click **Download raw file** on GitHub. In a terminal, go to the folder where you saved it. On macOS or Linux, run these commands once to install `requests` in a Python environment for the scripts.

```sh
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install requests
```

## I have one genome ID

Save [download_genome.py](download_genome.py). Replace `GENOME_ID` with the ID in the genome page's address. The script saves `GENOME_ID.fasta` in your current folder.

```sh
python3 download_genome.py GENOME_ID
```

## I have a collection link

Save [download_collection.py](download_collection.py). Copy the full link from the collection page and put it between the quotes. The script saves one FASTA per genome in `assemblies/`.

```sh
python3 download_collection.py 'PASTE_COLLECTION_URL_HERE'
```

The terminal hides your key while you type. If a download fails, rerun the same command. Both scripts skip files already downloaded.
