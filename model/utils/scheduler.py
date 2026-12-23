from torch.optim.lr_scheduler import _LRScheduler

class PolynomialDecayLR(_LRScheduler):

    def __init__(self, optimizer, warmup_updates, tot_updates, end_lr, power, last_epoch=-1, verbose=False):
        self.warmup_updates = warmup_updates
        self.tot_updates = tot_updates
        self.end_lr = end_lr
        self.power = power
        super(PolynomialDecayLR, self).__init__(optimizer, last_epoch, verbose)

    def get_lr(self):
        if self._step_count <= self.warmup_updates:
            self.warmup_factor = self._step_count / float(self.warmup_updates)
            return [self.warmup_factor * lr for lr in self.base_lrs]
        elif self._step_count >= self.tot_updates:
            return [self.end_lr for _ in self.base_lrs]
        else:
            warmup = self.warmup_updates
            pct_remaining = 1 - (self._step_count - warmup) / (
                self.tot_updates - warmup
            )
            return [(lr - self.end_lr) * pct_remaining ** self.power + self.end_lr
                    for lr in self.base_lrs]

    def _get_closed_form_lr(self):
        assert False
