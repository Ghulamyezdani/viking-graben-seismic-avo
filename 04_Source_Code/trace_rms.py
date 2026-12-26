"""Trace amplitude (rms, 3-5 s) for quality control and for the balancing step."""
from vg_io import *
if __name__ == "__main__":
    D = load_raw(); r = [np.sqrt((np.asarray(D[i:i + 12000, 750:1250], np.float64) ** 2).mean(1)) for i in range(0, len(D), 12000)]
    r = np.concatenate(r).reshape(NSHOT, NCHAN); np.save(os.path.join(WORK, "rms.npy"), r)
    print("dead traces:", int((r == 0).sum()))
