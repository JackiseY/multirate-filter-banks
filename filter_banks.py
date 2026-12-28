"""Three numerical checks for multirate analysis and reconstruction."""
from itertools import product
import csv
from pathlib import Path
import numpy as np

DESIGNS = [('Haar', 2, None), ('SRRC-32', 32, .35), ('SRRC-48', 48, .10)]

def expand(h, step):
    out = np.zeros((len(h)-1)*step+1)
    out[::step] = h
    return out

def tree(low, high):
    """Binary path order, most significant bit first. No trailing zero padding."""
    branches = (low, high)
    return np.stack([np.convolve(np.convolve(branches[a], expand(branches[b], 2)),
                                 expand(branches[c], 4))
                     for a,b,c in product(range(2), repeat=3)])

def analysis_pair():
    """401-tap complementary filters used in both stage and path checks."""
    n = np.arange(-200, 201)
    band = .5*np.cos(np.pi*n/2)*np.sinc(n/4)
    return band, (n==0)-band

def analysis_tree():
    filters = tree(*analysis_pair())
    np.testing.assert_allclose(filters.sum(0), np.arange(filters.shape[1])==1400, atol=1e-12)
    return filters

def prototype(length, beta):
    if beta is None:
        if length != 2:
            raise ValueError("The Haar prototype has two taps")
        return np.ones(2)/np.sqrt(2)
    if length <= 0 or length % 2 or not 0 < beta <= 1:
        raise ValueError("Expected a positive even length and roll-off in (0, 1]")
    t = np.arange(length) - (length-1)/2
    # The supplied designs do not sample the removable singularities.
    if np.any(np.isclose(2 * beta * np.abs(t), 1)):
        raise ValueError("This prototype would sample a singular point of the expression")
    numerator = 2*beta*np.cos((1+beta)*np.pi*t/2) + np.sin((1-beta)*np.pi*t/2)/t
    return np.sqrt(2)*numerator/(np.pi*(1-4*beta**2*t**2))

def synthesize(x, h):
    """Critically sampled direct bank with time-reversed synthesis."""
    m, length = h.shape
    if not len(x) or not m or not length:
        raise ValueError("Expected a nonempty signal and filters")
    out = np.zeros(len(x)+2*(length-1))
    for row in h:
        subband = np.convolve(x,row)[::m]
        part = np.convolve(expand(subband,m),row[::-1])
        out[:len(part)] += part
    return out[length-1:length-1+len(x)]

def orthogonal(x):
    h = np.array([[1,3,5,7],[-3,1,-7,5],[-5,7,1,-3],[-7,-5,3,1]],float)
    np.testing.assert_array_equal(h.T @ h,84*np.eye(4))
    direct = synthesize(x,h)
    # Block m contains x[4m] down to x[4m-3].
    blocks = np.pad(x,(3,(-(len(x)+3))%4)).reshape(-1,4)[:,::-1]
    reconstructed = ((blocks @ h.T) @ h)[:,::-1].ravel()[3:3+len(x)]
    np.testing.assert_allclose(direct, reconstructed, atol=1e-12, rtol=0)
    np.testing.assert_allclose(direct, 84*x, atol=1e-12, rtol=0)
    return np.max(np.abs(direct/84-x))

def main():
    analysis_tree()
    rng = np.random.default_rng(538)
    x = rng.standard_normal(128)
    print('4-channel max error after gain correction:', orthogonal(rng.standard_normal(400)))
    rows = []
    for name, length, beta in DESIGNS:
        h = prototype(length,beta)
        bank = tree(h, h*(-1.)**np.arange(length))
        delay = bank.shape[1]-1
        assert delay == 7*(length-1)
        y = synthesize(x,bank)
        rel = np.linalg.norm(x-y)/np.linalg.norm(x)
        assert rel < (1e-12 if beta is None else .02)
        print(f'{name:10s}  delay {delay:3d}  relative error {100*rel:.5f}%')
        rows.append([name,length,beta,delay,format(rel,'.12g')])
    out = Path(__file__).parent/'results'
    out.mkdir(exist_ok=True)
    with (out/'numpy-check.csv').open('w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['design','taps','rolloff','delay_samples','relative_l2_error'])
        w.writerows(rows)

if __name__ == '__main__':
    main()
