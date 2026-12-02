"""python -m TileSeqDemux runs the same command as bin/tileseq_demux, from a clone that is not installed."""
import sys

from TileSeqDemux.cli import main

sys.exit(main())