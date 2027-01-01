# SPDX-License-Identifier: GPL-3.0-only
import contextlib
import hashlib
import io
import json
from math import fsum
from pathlib import Path
import tempfile
import unittest
from unittest import mock

from emris import residual_evidence
from emris.residuals import residual_samples


class EvidenceTests(unittest.TestCase):
    def test_command_and_files(self):
        with tempfile.TemporaryDirectory() as root:
            out = Path(root)/"evidence"
            with contextlib.redirect_stdout(io.StringIO()) as stdout:
                self.assertEqual(residual_evidence.main([str(out), "--seed", "3"]), 0)
            evidence = json.loads((out/"evidence.json").read_text())
            self.assertEqual(json.loads(stdout.getvalue()), evidence)
            self.assertEqual(evidence["qualification"], "numerical fixture")
            self.assertEqual({p.name for p in out.iterdir()},
                             set(evidence["files_sha256"]) | {"evidence.json"})
            for name, digest in evidence["files_sha256"].items():
                self.assertEqual(hashlib.sha256((out/name).read_bytes()).hexdigest(), digest)
            x = json.loads((out/"samples.json").read_text())
            for r, n, u, e in zip(x["residual"], x["noise"], x["unsubtracted_signal"],
                                  x["subtraction_error"], strict=True):
                self.assertAlmostEqual(r/1e-20, fsum((n, u, e))/1e-20, places=12)
            first = {p.name: p.read_bytes() for p in out.iterdir()}
            residual_evidence.write(Path(root)/"again", 3)
            self.assertEqual(first, {p.name: p.read_bytes()
                                     for p in (Path(root)/"again").iterdir()})
            with self.assertRaises(FileExistsError):
                residual_evidence.write(out, 3)

    def test_source_states(self):
        sources, partition = residual_evidence.catalogue()
        states = {k: s["state"] for k, s in sources.items()}
        self.assertEqual({k for k, v in states.items() if v == "subtracted"}, partition.subtracted)
        # Each state is populated, and a loud source can stay unresolved.
        self.assertEqual(set(states.values()), {"undetected", "detected_unresolved",
                                                "resolved_unsubtracted", "subtracted"})
        self.assertEqual(states[max(sources, key=lambda k: sources[k]["snr"])],
                         "detected_unresolved")

    def test_seeds(self):
        for seed in range(4):
            self.assertTrue(residual_evidence.build(seed)[2]["passed"], seed)
        for seed in (-1, 1.5, True, 2**53):
            with self.assertRaises(ValueError):
                residual_evidence.build(seed)

    def test_wrong_subtraction_is_reported(self):
        def added(truth, estimates, noise):
            return residual_samples(truth, {k: [-x for x in v] for k, v in estimates.items()}, noise)

        with mock.patch.object(residual_evidence, "residual_samples", added):
            evidence = residual_evidence.build(1)[2]
        self.assertFalse(evidence["passed"])
        for name in ("coherent_power_error", "subtraction_error_power_standard_errors"):
            self.assertFalse(evidence["checks"][name]["passed"])


if __name__ == "__main__":
    unittest.main()
