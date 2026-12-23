"""Observations of the unidentified DR4 solar system sources (type 5) and of the unnumbered designations, from the archive; one parquet each."""
import sys; sys.path[:0]=['.']
import duckdb,pandas as pd,time; from gdr4 import tap
D='data/solarsystem/unk/'
C='source_id,transit_id,observation_id,epoch,epoch_utc,ra,dec,position_angle_scan,ra_error_systematic,dec_error_systematic,ra_error_random,dec_error_random,g_mag,x_gaia,y_gaia,z_gaia,vx_gaia,vy_gaia,vz_gaia,fov,level_of_confidence,astrometric_outcome_transit'
def grab(ids,f,n=300):
    R=[]
    for i in range(0,len(ids),n):
        q=f"select {C} from gaiadr4.sso_observation where source_id in ({','.join(map(str,ids[i:i+n]))})"
        for a in range(5):
            try: R.append(tap.tap(q,timeout=600)); break
            except Exception as ex: print(i,repr(ex)[:120],flush=True); time.sleep(30)
        if i//n%10==0: print(f,i,sum(map(len,R)),flush=True)
        time.sleep(.5)
    pd.concat(R).to_parquet(D+f)
def main():
    s=duckdb.connect().execute("select source_id,number_mp,denomination,type,n_observations,n_observations_fit from read_parquet('data/solarsystem/src/*.parquet')").df(); s.to_parquet(D+'src.parquet'); print(s.groupby('type').agg(n=('source_id','size'),obs=('n_observations','median')))
    u=s[s.type==5]; print(len(u),u.denomination.head(3).tolist()); grab(u.source_id.tolist(),'type5.parquet'); v=s[(s.number_mp<=0)&(s.type!=5)]; print(v.type.value_counts()); grab(v.source_id.tolist(),'unnum.parquet')
if __name__=='__main__': main()
