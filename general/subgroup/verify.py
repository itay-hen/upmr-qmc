"""Independent full trace check."""
import numpy as np
import subprocess
log=subprocess.check_output(['./sgtest'],text=True)
X=np.array([[0.,1.],[1.,0.]])
Z=np.diag([-1.,1.])
I=np.eye(2)
H=np.kron(.21*Z-.8*X,I)+np.kron(I,-.13*Z-.7*X)-.55*np.kron(X,X)
Zed=np.exp(-1.25*np.linalg.eigvalsh(H)).sum()
Zhb=float(log.split('full ')[1].split()[0])
print(log,end='')
print('ED full',Zed)
assert abs(Zed-Zhb)<1e-12
Hsigned=np.kron(.21*Z+.8*X,I)+np.kron(I,-.13*Z+.7*X)+.55*np.kron(X,X)
ratio=np.exp(-1.25*np.linalg.eigvalsh(Hsigned)).sum()/Zed
mean=float(log.split('sign ')[1].split()[0])
print('ED sign',ratio)
assert abs(Zed-float(log.split('modulus ')[1].split()[0]))<1e-12
assert abs(mean-ratio)<6*np.sqrt((1-ratio**2)/30000)
