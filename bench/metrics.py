"""Retrospective scores on complete grids. Zero denotes background or unknown."""
import numpy as np


def _run_mask(v, n):
    if v.shape[0] < n:
        return np.zeros(v.shape[1], bool)
    size = v.shape[0] - n + 1
    same = v[:size] > 0
    for i in range(1, n):
        same &= v[:size] == v[i:i + size]
    return same.any(axis=0)


def counts(pred, inside, support, label):
    """All inputs have shape [section, column]. The reference is never interpolated."""
    if pred.shape != support.shape or pred.shape != inside.shape:
        raise ValueError("The methods must share the same index grid")
    hit = inside & (pred == label)
    wrong = inside & (pred > 0) & (pred != label)
    sustained = _run_mask(np.where(wrong & support, pred, 0), 6)
    return {
        "total": pred.size,
        "visible": int(support.sum()),
        "hit": int((hit & support).sum()),
        "wrong": int((wrong & support).sum()),
        "hit_all": int(hit.sum()),
        "wrong_all": int(wrong.sum()),
        "outside": int((~inside).sum()),
        "columns": pred.shape[1],
        "sustained": int(sustained.sum()),
    }


class Reference:
    """Cache only the evaluation arrays for one simulated pair of curves."""
    def __init__(self, labels, strip):
        oriented = labels if strip.depth == "x" else labels.swapaxes(1, 2)
        self.target = strip.label
        self.labels = labels
        self.rays = oriented[33:224, strip.start:strip.stop]
        self.support = (self.rays == self.target).any(axis=2)

    def depth(self, estimate):
        q = estimate[1:-1]
        if q.shape != self.support.shape or not np.isfinite(q).all():
            raise ValueError("An invalid or incomplete prediction cannot be scored")
        idx = np.rint(q).astype(np.int32)
        inside = (idx >= 0) & (idx < self.rays.shape[-1])
        pred = np.take_along_axis(self.rays, np.where(inside, idx, 0)[..., None],
                                  axis=2)[..., 0]
        return counts(pred, inside, self.support, self.target)

    def xyz(self, xyz):
        """Coarser shared grid. Lookup uses the actual predicted XYZ from each tool."""
        if not np.isfinite(xyz).all():
            raise ValueError("Non-finite XYZ vertex")
        c = np.rint(xyz[..., ::-1]).astype(np.int32)
        inside = ((c >= 0) & (c < self.labels.shape)).all(axis=2)
        pred = np.zeros(inside.shape, dtype=self.labels.dtype)
        pred[inside] = self.labels[tuple(c[inside].T)]
        return counts(pred, inside, self.support[1::2, ::2], self.target)


def ordering(strips, estimates):
    """Check physical depth order among adjacent traces of each chart."""
    pairs = reversed_count = near = 0
    for u in range(min(s.start for s in strips), max(s.stop for s in strips)):
        cols = [(q[0, u - s.start], q[1:-1, u - s.start])
                for q, s in zip(estimates, strips) if s.start <= u < s.stop]
        if len(cols) > 1:
            cols.sort(key=lambda pair: pair[0])
            delta = np.diff(np.stack([q for _, q in cols]), axis=0)
            pairs += delta.size
            reversed_count += int((delta <= 0).sum())
            near += int((delta < 1).sum())
    return {"pairs": pairs, "reversed": reversed_count, "under_one": near}
