#!/usr/bin/env python3
"""Verify the arxiv-recent-leads query covers expected papers.

This test makes live network calls to the arXiv API; it is not part of
test_ym_watch.py because that file uses mocks for isolation.

Run: python3 -B docs/plans/yang-mills-mass-gap/watch/test_arxiv_query.py
"""
import json
import sys
import unittest
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path


def fetch_arxiv_ids(url, timeout=30):
    """Fetch arXiv API and return set of paper IDs (without version suffix)."""
    request = urllib.request.Request(url, headers={
        'User-Agent': 'mathphysics-test/1.0',
    })
    with urllib.request.urlopen(request, timeout=timeout) as response:
        data = response.read()
    root = ET.fromstring(data)
    ns = {'atom': 'http://www.w3.org/2005/Atom'}
    ids = set()
    for entry in root.findall('atom:entry', ns):
        arxiv_id_full = entry.find('atom:id', ns).text
        arxiv_id = arxiv_id_full.split('/abs/')[-1] if '/abs/' in arxiv_id_full else arxiv_id_full
        arxiv_id = arxiv_id.split('v')[0]  # strip version
        ids.add(arxiv_id)
    return ids


class ArxivQueryCoverage(unittest.TestCase):
    """Test that the arxiv-recent-leads query captures known relevant papers."""

    @classmethod
    def setUpClass(cls):
        sources_path = Path(__file__).parent / 'sources.json'
        with sources_path.open() as f:
            sources = json.load(f)
        arxiv_source = next(s for s in sources if s['id'] == 'arxiv-recent-leads')
        cls.query_url = arxiv_source['url']

    def test_query_returns_expected_papers(self):
        """The query should return known Yang-Mills gap-related papers."""
        # Papers expected to appear in results (posted Nov-Dec 2026)
        expected_papers = {
            '2612.06189',  # Meurice TRG (title: Yang-Mills gap, not mass gap)
            '2612.00849',  # Glueball bound state and mass gap
            '2611.39042',  # Anisotropic lattice Yang-Mills: mass gap
            '2612.00046',  # Understanding Yang-Mills Existence and Mass Gap
            '2612.01496',  # Infrared TQFT and Confining Yang-Mills
        }
        found = fetch_arxiv_ids(self.query_url)
        missing = expected_papers - found
        self.assertEqual(missing, set(),
            f"Query should include: {missing}. Found {len(found)} papers total.")

    def test_query_sorted_by_submission_date(self):
        """Results should be sorted by submission date, most recent first."""
        self.assertIn('sortBy=submittedDate', self.query_url)
        self.assertIn('sortOrder=descending', self.query_url)

    def test_query_uses_relevant_categories(self):
        """Query should restrict to math-ph, math.PR, hep-th, hep-lat, math.AP."""
        # URL-decoded: cat:math-ph OR cat:math.PR OR cat:hep-th OR cat:hep-lat OR cat:math.AP
        self.assertIn('cat%3Amath-ph', self.query_url)
        self.assertIn('cat%3Amath.PR', self.query_url)
        self.assertIn('cat%3Ahep-th', self.query_url)
        self.assertIn('cat%3Ahep-lat', self.query_url)
        self.assertIn('cat%3Amath.AP', self.query_url)


if __name__ == '__main__':
    unittest.main(verbosity=2)
