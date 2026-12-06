#!/usr/bin/env python3
"""Pure-C-friendly Micro-CNN architectures for Stage-2 face verification & 4-D tight box regression.

Uses ONLY Conv3x3, Depthwise Conv3x3, Pointwise Conv1x1, ReLU, BatchNorm (BN-foldable),
residual add (when cin == cout and stride == 1), GAP, and Linear.
Zero SiLU/SE/concat branches -> ~120 lines of portable C11 for pure-C inference.
"""
import copy
import torch
import torch.nn as nn
import torch.nn.functional as F


class DSBlock(nn.Module):
    """Depthwise-separable 3x3 + 1x1 block with optional identity residual."""

    def __init__(self, cin, cout, stride=1):
        super().__init__()
        self.use_res = (cin == cout and stride == 1)
        self.dw = nn.Conv2d(cin, cin, 3, stride=stride, padding=1, groups=cin, bias=False)
        self.bn1 = nn.BatchNorm2d(cin)
        self.pw = nn.Conv2d(cin, cout, 1, stride=1, padding=0, bias=False)
        self.bn2 = nn.BatchNorm2d(cout)

    def forward(self, x):
        h = F.relu(self.bn1(self.dw(x)), inplace=True)
        h = self.bn2(self.pw(h))
        if self.use_res:
            h = h + x
        return F.relu(h, inplace=True)


class MicroFaceNet(nn.Module):
    """Configurable tiny grayscale verifier + 4-D tight box regressor [dr, dc, dlog_h, dlog_w]."""

    CONFIGS = {
        # name: (in_sz, stem_c, [(cout, stride), ...], grid_sz, box_hid)
        "micro24_xs": (
            24, 16,
            [(24, 1), (32, 2), (32, 1), (48, 2), (48, 1)],  # 24->12->6->3
            3, 32,
        ),
        "micro32_s": (
            32, 24,
            [(32, 1), (48, 2), (48, 1), (64, 2), (64, 1), (80, 2), (80, 1)],  # 32->16->8->4->2
            2, 48,
        ),
        "micro48_m": (
            48, 24,
            [(32, 1), (64, 2), (64, 1), (64, 1), (96, 2), (96, 1), (96, 1), (128, 2), (128, 1)],  # 48->24->12->6->3
            3, 64,
        ),
        "micro48_l": (
            48, 32,
            [(48, 1), (96, 2), (96, 1), (96, 1), (144, 2), (144, 1), (144, 1), (192, 2), (192, 1), (192, 1)],  # 48->24->12->6->3
            3, 96,
        ),
    }

    def __init__(self, arch="micro24_xs"):
        super().__init__()
        in_sz, stem_c, spec, grid_sz, box_hid = self.CONFIGS[arch]
        self.arch = arch
        self.in_sz = in_sz
        self.stem = nn.Sequential(
            nn.Conv2d(1, stem_c, 3, stride=2, padding=1, bias=False),
            nn.BatchNorm2d(stem_c),
            nn.ReLU(inplace=True),
        )
        layers = []
        c = stem_c
        for cout, st in spec:
            layers.append(DSBlock(c, cout, stride=st))
            c = cout
        self.blocks = nn.Sequential(*layers)
        self.out_c = c
        self.grid_sz = grid_sz
        self.fc_cls = nn.Linear(c, 1)
        self.fc_box = nn.Sequential(
            nn.Linear(c * grid_sz * grid_sz, box_hid, bias=False),
            nn.BatchNorm1d(box_hid),
            nn.ReLU(inplace=True),
            nn.Linear(box_hid, 4),
        )

    def forward(self, x):
        # x can be (B, 1, 48, 48) or already (B, 1, in_sz, in_sz)
        if x.shape[-1] != self.in_sz or x.shape[-2] != self.in_sz:
            x = F.interpolate(x, size=(self.in_sz, self.in_sz), mode="bilinear", align_corners=True)
        h = self.stem(x)
        h = self.blocks(h)
        pooled = h.mean(dim=(2, 3))
        logit = self.fc_cls(pooled).squeeze(-1)
        box4 = self.fc_box(h.flatten(1))
        return logit, box4


def count_params_and_macs(model):
    """Exact parameter count (after BN folding) and MACs per crop."""
    nparams = 0
    for m in model.modules():
        if isinstance(m, nn.Conv2d):
            nparams += m.weight.numel() + m.out_channels  # folded bias
        elif isinstance(m, nn.Linear):
            nparams += m.weight.numel() + (m.bias.numel() if m.bias is not None else 0)
    macs = [0]

    def hook_conv(m, inp, out):
        _, _, oh, ow = out.shape
        kh, kw = m.kernel_size
        macs[0] += (m.in_channels // m.groups) * m.out_channels * kh * kw * oh * ow

    def hook_lin(m, inp, out):
        macs[0] += m.in_features * m.out_features

    hooks = []
    for m in model.modules():
        if isinstance(m, nn.Conv2d):
            hooks.append(m.register_forward_hook(hook_conv))
        elif isinstance(m, nn.Linear):
            hooks.append(m.register_forward_hook(hook_lin))
    model.eval()
    with torch.no_grad():
        dev = next(model.parameters()).device
        model(torch.zeros(1, 1, model.in_sz, model.in_sz, device=dev))
    for h in hooks:
        h.remove()
    return nparams, macs[0]


def fold_bn_and_fake_quant_int8(model):
    """Return a deep copy with Conv+BN folded and per-output-channel symmetric int8 weight quantization."""
    m = copy.deepcopy(model).eval()

    def _fold(conv, bn):
        w = conv.weight.data
        b = conv.bias.data if conv.bias is not None else torch.zeros(conv.out_channels, device=w.device)
        inv_std = bn.weight.data / torch.sqrt(bn.running_var.data + bn.eps)
        w_f = w * inv_std.view(-1, 1, 1, 1)
        b_f = (b - bn.running_mean.data) * inv_std + bn.bias.data
        # Per-channel symmetric int8 weight quantization [-127, 127]
        max_abs = w_f.abs().amax(dim=(1, 2, 3), keepdim=True).clamp(min=1e-8)
        scale = max_abs / 127.0
        w_q = torch.round(w_f / scale).clamp(-127.0, 127.0) * scale
        conv.weight.data.copy_(w_q)
        if conv.bias is None:
            conv.bias = nn.Parameter(b_f.clone())
        else:
            conv.bias.data.copy_(b_f)
        # Turn BN into identity
        bn.weight.data.fill_(1.0)
        bn.bias.data.zero_()
        bn.running_mean.data.zero_()
        bn.running_var.data.fill_(1.0)
        bn.eps = 0.0

    _fold(m.stem[0], m.stem[1])
    for blk in m.blocks:
        _fold(blk.dw, blk.bn1)
        _fold(blk.pw, blk.bn2)
    # Fold BN1d into fc_box[0] if present, then quantize linear layers per output row
    if isinstance(m.fc_box[1], nn.BatchNorm1d):
        lin, bn = m.fc_box[0], m.fc_box[1]
        w = lin.weight.data
        b = lin.bias.data if lin.bias is not None else torch.zeros(lin.out_features, device=w.device)
        inv_std = bn.weight.data / torch.sqrt(bn.running_var.data + bn.eps)
        w_f = w * inv_std.view(-1, 1)
        b_f = (b - bn.running_mean.data) * inv_std + bn.bias.data
        lin.weight.data.copy_(w_f)
        if lin.bias is None:
            lin.bias = nn.Parameter(b_f.clone())
        else:
            lin.bias.data.copy_(b_f)
        bn.weight.data.fill_(1.0)
        bn.bias.data.zero_()
        bn.running_mean.data.zero_()
        bn.running_var.data.fill_(1.0)
        bn.eps = 0.0

    for lin in (m.fc_cls, m.fc_box[0], m.fc_box[-1]):
        w = lin.weight.data
        max_abs = w.abs().amax(dim=1, keepdim=True).clamp(min=1e-8)
        scale = max_abs / 127.0
        lin.weight.data.copy_(torch.round(w / scale).clamp(-127.0, 127.0) * scale)
    return m
