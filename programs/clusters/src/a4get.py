"""Official DR4 non-single-star rows for all cluster and field giants (same id list as a2get.py) -> data/clusters/nssb_<table>.parquet"""
import sys, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import bulk
ids = pd.read_parquet("data/clusters/ap_ApRvs.parquet", columns=["source_id"]).source_id.values
for t in sys.argv[1:] or ["NssTwoBodyOrbit", "NssAccelerationAstro", "NssNonLinearSpectro"]: d = bulk.get("Non-single_stars/" + t, ids, None, nt=5); d.to_parquet(f"data/clusters/nssb_{t}.parquet"); print(d.nss_solution_type.value_counts().to_string() if "nss_solution_type" in d else d.shape, flush=True)
