import contextlib
import gzip
import io
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

from download_collection import main


def response(status=200, *, data=None, content=b"", location=""):
    return Mock(status_code=status, json=Mock(return_value=data), content=content,
                headers={"Location": location})


class CollectionTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.output = Path(directory.name)
        self.command = [
            "https://next.pathogen.watch/collections/example-a-study",
            "-o", directory.name,
        ]

    def run_cli(self, replies):
        with (
            patch.dict(os.environ, {"PATHOGENWATCH_API_KEY": "example-key"}),
            patch("download_collection.requests.get", side_effect=replies) as get,
            contextlib.redirect_stderr(io.StringIO()) as messages,
        ):
            status = main(self.command)
        return status, get.call_args_list, messages.getvalue()

    def test_downloads_collection_across_pages(self):
        fasta = b">example\nACGTN\n"
        link = response(302, location="https://storage.example/download")
        status, calls, _ = self.run_cli([
            response(data={"size": 2}),
            response(data={"genomes": [{"uuid": "first"}], "hasMore": True}),
            response(data={"genomes": [{"uuid": "second"}], "hasMore": False}),
            link, response(content=gzip.compress(fasta)),
            link, response(content=fasta),
        ])
        self.assertEqual(status, 0)
        self.assertEqual(calls[2].kwargs["params"], {"uuid": "example", "page": 2})
        self.assertEqual(calls[3].kwargs["headers"], {"X-API-Key": "example-key"})
        self.assertNotIn("headers", calls[4].kwargs)
        self.assertEqual((self.output / "first.fasta").read_bytes(), fasta)
        self.assertEqual((self.output / "second.fasta").read_bytes(), fasta)

    def test_keeps_existing_file_and_rejects_invalid_fasta(self):
        existing = self.output / "first.fasta"
        existing.write_bytes(b">existing\nACGT\n")
        status, calls, log = self.run_cli([
            response(data={"size": 2}),
            response(data={"genomes": [{"uuid": "first"}, {"uuid": "second"}], "hasMore": False}),
            response(302, location="https://storage.example/download"),
            response(content=b">no-sequence\n"),
        ])
        self.assertEqual(status, 1)
        self.assertIn("Already downloaded", log)
        self.assertIn("not nucleotide FASTA", log)
        self.assertEqual(len(calls), 4)
        self.assertEqual(existing.read_bytes(), b">existing\nACGT\n")
        self.assertFalse((self.output / "second.fasta").exists())

    def test_stops_before_downloading_if_membership_is_incomplete(self):
        status, calls, log = self.run_cli([
            response(data={"size": 2}),
            response(data={"genomes": [{"uuid": "first"}], "hasMore": False}),
        ])
        self.assertEqual(status, 1)
        self.assertEqual(len(calls), 2)
        self.assertIn("listed 1 of 2 genomes", log)


if __name__ == "__main__":
    unittest.main()
