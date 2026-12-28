"""Recompute the path order and plot the positive-frequency responses."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from filter_banks import analysis_tree

def main():
    response = np.abs(np.fft.rfft(analysis_tree(), 8192, axis=1))
    w = np.linspace(0,1,response.shape[1])
    labels = np.argmax(response[:,128::256],axis=0)
    assert len(set(labels[:8])) == 8
    np.testing.assert_array_equal(labels,labels[::-1])
    print('Dominant channels at interval midpoints from 0 to pi:', labels)
    fig, axes = plt.subplots(8,1,figsize=(11,8),sharex=True,layout='constrained')
    for k,ax in zip(labels[:8],axes):
        ax.plot(w,response[k],color='#00766d',lw=1.2)
        ax.set(ylabel=f'{k:03b}',xlim=(0,1),ylim=(-.08,1.18),yticks=[0,1])
        ax.yaxis.label.set_rotation(0)
        ax.yaxis.labelpad = 25
        ax.grid(alpha=.18)
    axes[0].set_title('Eight paths ordered by first dominant interval')
    axes[-1].set_xlabel('Angular frequency / π')
    fig.savefig(Path(__file__).parent/'results/responses.png',dpi=150)

if __name__ == '__main__':
    main()
