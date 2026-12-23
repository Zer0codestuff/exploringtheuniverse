"""Goal F: raw epochs of the second held-out sample (parallax 5 to 10 mas, G < 16) from the bulk store"""
import sys; sys.path[:0] = ["programs/dynamics", "."]
import pandas as pd, cdnraw
if __name__ == "__main__": d = pd.read_parquet("data/dynamics/dwd/sample2.parquet"); print(len(d)); print(cdnraw.fetch(d.source_id.tolist(), 2))
