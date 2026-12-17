from pathlib import Path
import csv,sys
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import recalculate as r

def test_restart_conversion_from_initial_values_to_dimensional(tmp_path):
    source=tmp_path/'input.csv';target=tmp_path/'output.csv'
    a=np.tile([0.,.01,-.02,.5,.75,-.25,1e-5],(101,1));a[:,0]=np.arange(101)
    with source.open('w') as f:
        f.write('PointID,"x","y","Pressure","Velocity_x","Velocity_y","Nu_Tilde"\n')
        np.savetxt(f,a,delimiter=',')
    assert r.dimensional_seed(source,target)==101
    b=np.genfromtxt(target,delimiter=',',skip_header=1)
    np.testing.assert_allclose(b[:,:3],a[:,:3])
    np.testing.assert_allclose(b[:,3],a[:,3]*r.C['density_kg_m3']*r.C['speed_m_s']**2)
    np.testing.assert_allclose(b[:,4:6],a[:,4:6]*r.C['speed_m_s'])
    np.testing.assert_allclose(b[:,6],a[:,6]*r.C['speed_m_s'])

def test_option_replacement_cannot_hide_duplicates():
    assert r.set_options('CFL_NUMBER= 1\n',{'CFL_NUMBER':'30'}).count('CFL_NUMBER')==1
    with pytest.raises(ValueError):r.set_options('TIME_STEP= 1\nTIME_STEP= 2\n',{'TIME_STEP':'0.1'})


@pytest.mark.parametrize('dt,end,inner',[(0.,8.,25),(.1,.1,25),(.1,8.,0),(float('nan'),8.,25)])
def test_invalid_time_setup_is_rejected_before_io(dt,end,inner):
    with pytest.raises(ValueError):r.unsteady('clean',True,dt,end,inner)
