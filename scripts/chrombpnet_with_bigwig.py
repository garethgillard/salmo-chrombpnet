"""Run the chrombpnet command line with a cut-site bigwig that was made beforehand.

ChromBPNet's pipelines (`chrombpnet bias pipeline`, `chrombpnet pipeline`) start by converting the reads to a bigwig.
That conversion does not depend on the fold, so scripts/03_bigwig.sbatch runs it once per dataset with ChromBPNet's
own reads_to_bigwig. This wrapper then replaces that first step with a link to the finished bigwig; everything else
is the unchanged tool. The reads option the command line still requires (-ibam, -ifrag or -itag) is not read: give
it the file that says where the reads came from, for the record in ChromBPNet's args.json.

Usage, inside the image:  CHROMBPNET_BIGWIG=<bigwig> python chrombpnet_with_bigwig.py <chrombpnet arguments>
"""
import os

import chrombpnet.helpers.preprocessing.reads_to_bigwig as reads_to_bigwig


def link_bigwig(args):
    bigwig = os.environ["CHROMBPNET_BIGWIG"]
    if not os.path.isfile(bigwig):
        raise SystemExit(f"CHROMBPNET_BIGWIG is not a file: {bigwig}")
    os.symlink(bigwig, args.output_prefix + "_unstranded.bw")
    print("Using the bigwig made beforehand:", bigwig)


reads_to_bigwig.main = link_bigwig

from chrombpnet.CHROMBPNET import main  # noqa: E402  (after the replacement above)

main()
