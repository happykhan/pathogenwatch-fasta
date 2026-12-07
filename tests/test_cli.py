import contextlib
import gzip
import io
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

import pathogenwatch_fasta as cli


class DownloaderTests(unittest.TestCase):
    def test_search_paginates_to_requested_limit(self):
        pages = [
            {"genomes": [{"uuid": "first"}], "meta": {"count": 2, "endCursor": "next"}},
            {"genomes": [{"uuid": "second"}], "meta": {"count": 2}},
        ]
        with patch.object(cli, "api_json", side_effect=pages) as api:
            self.assertEqual([row["uuid"] for row in cli.search("573", "147", 2)],
                             ["first", "second"])
        self.assertEqual(api.call_args.kwargs["params"]["after"], "next")

    def test_collection_url_and_pagination(self):
        uuid = cli.collection_id("https://next.pathogen.watch/collections/example-name")
        pages = [
            {"uuid": uuid, "size": 2},
            {"genomes": [{"uuid": "first"}], "hasMore": True},
            {"genomes": [{"uuid": "second"}], "hasMore": False},
        ]
        with patch.object(cli, "api_json", side_effect=pages) as api:
            self.assertEqual([row["uuid"] for row in cli.collection(uuid, None)], ["first", "second"])
        self.assertEqual(api.call_args.kwargs["params"]["page"], 2)

    def test_fetch_collection_downloads_its_members(self):
        url = "https://pathogen.watch/collections/example-a-study"
        with tempfile.TemporaryDirectory() as directory:
            with (
                patch.dict(os.environ, {"PATHOGENWATCH_API_KEY": "demo-key"}),
                patch.object(cli, "collection", return_value=[{"uuid": "first"}, {"uuid": "second"}]) as members,
                patch.object(cli, "download", return_value=b">example\nACGT\n") as download,
                contextlib.redirect_stderr(io.StringIO()),
            ):
                self.assertEqual(cli.main(["fetch", "--collection", url, "-o", directory]), 0)
            members.assert_called_once_with("example", "demo-key")
            self.assertEqual([call.args[0] for call in download.call_args_list], ["first", "second"])
            self.assertEqual(sorted(p.name for p in Path(directory).iterdir()),
                             ["first.fasta", "second.fasta"])

    def test_redirect_uses_a_fresh_request_and_decompresses_fasta(self):
        fasta = b">example\nACGTN\n"
        redirect = Mock(status_code=302, headers={"Location": "https://storage.example/signed"})
        assembly = Mock(status_code=200, content=gzip.compress(fasta))
        with patch.object(cli.requests, "request", side_effect=[redirect, assembly]) as request:
            self.assertEqual(cli.download("example", "demo-key"), fasta)
        api_call, storage_call = request.call_args_list
        self.assertEqual(api_call.kwargs["headers"], {"X-API-Key": "demo-key"})
        self.assertFalse(api_call.kwargs["allow_redirects"])
        self.assertNotIn("headers", storage_call.kwargs)

    def test_rerun_skips_successes_and_failed_download_leaves_no_file(self):
        with tempfile.TemporaryDirectory() as directory:
            args = ["fetch", "bad", "good", "--outdir", directory]
            stderr = io.StringIO()
            with patch.dict(os.environ, {"PATHOGENWATCH_API_KEY": "demo-key"}):
                with contextlib.redirect_stderr(stderr):
                    with patch.object(cli, "download", side_effect=[
                        cli.PathogenwatchError("HTTP 404"), b">good\nACGT\n",
                    ]):
                        self.assertEqual(cli.main(args), 1)
                    with patch.object(cli, "download", return_value=b">bad\nACGT\n") as download:
                        self.assertEqual(cli.main(args), 0)
                        download.assert_called_once_with("bad", "demo-key")
            self.assertEqual(sorted(p.name for p in Path(directory).iterdir()),
                             ["bad.fasta", "good.fasta"])

    def test_invalid_fasta_and_traversal_are_rejected(self):
        for data in (b"<html>error</html>", b">empty\n", b">empty\n>valid\nACGT\n", b"\x1f\x8b"):
            with self.subTest(data=data), self.assertRaises(cli.PathogenwatchError):
                cli.validate_fasta(data)
        with self.assertRaises(ValueError):
            cli.genome_id("../example")


if __name__ == "__main__":
    unittest.main()
