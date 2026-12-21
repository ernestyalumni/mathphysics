"""Run the frozen independent verifier with the generator's registered depth."""
import sys

reviewer_directory = sys.argv.pop(1)
sys.path.insert(0, reviewer_directory)
import d0d_primary_replay as replay

replay.chart.DEPTH = 24
replay.main()
