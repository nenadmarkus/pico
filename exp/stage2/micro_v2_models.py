#!/usr/bin/env python3
"""Exp 4.1 MicroV2 — High-accuracy Pure-C-friendly Stage-2 Micro-CNNs:
  - Early stages (24x24, 12x12): MBConv inverted residuals (expand -> DW3x3 -> linear PW1x1) + Hard-Swish
  - Late stages (6x6, 3x3): Full 3x3 residual blocks (Conv3x3 -> Conv3x3 + SE + residual) + Hard-Swish
  - Spatial 3x3 Feature-Map KD projector (training-only, discarded at export!)
  - All BatchNorms fold cleanly into Conv/Linear weights for per-channel symmetric INT8 export.
"""
import copy
import torch
import torch.nn as nn
import torch.nn.functional as F


def hswish(x):
    return x * F.relu6(x + 3.0, inplace=False) * (1.0 / 6.0)


def hsigmoid(x):
    return F.relu6(x + 3.0, inplace=False) * (1.0 / 6.0)


class HardSE(nn.Module):
    """Tiny Squeeze-and-Excite with Hard-Sigmoid (pure-C trivial, <0.5% MACs)."""

    def __init__(self, c, r=4):
        super().__init__()
        hid = max(8, c // r)
        self.fc1 = nn.Linear(c, hid)
        self.fc2 = nn.Linear(hid, c)

    def forward(self, x):
        s = x.mean(dim=(2, 3))
        s = hsigmoid(self.fc2(F.relu(self.fc1(s), inplace=True)))
        return x * s[:, :, None, None]


class MBConvBlock(nn.Module):
    """Inverted residual: PW1x1 expand (HSwish) -> DW3x3 (HSwish) -> linear PW1x1 project (+res)."""

    def __init__(self, cin, cout, exp_c, stride=1):
        super().__init__()
        self.use_res = (cin == cout and stride == 1)
        self.pw_exp = nn.Conv2d(cin, exp_c, 1, stride=1, padding=0, bias=False)
        self.bn1 = nn.BatchNorm2d(exp_c)
        self.dw = nn.Conv2d(exp_c, exp_c, 3, stride=stride, padding=1, groups=exp_c, bias=False)
        self.bn2 = nn.BatchNorm2d(exp_c)
        self.pw_proj = nn.Conv2d(exp_c, cout, 1, stride=1, padding=0, bias=False)
        self.bn3 = nn.BatchNorm2d(cout)

    def forward(self, x):
        h = hswish(self.bn1(self.pw_exp(x)))
        h = hswish(self.bn2(self.dw(h)))
        h = self.bn3(self.pw_proj(h))  # Linear bottleneck (no trailing activation!)
        return (h + x) if self.use_res else h


class FullRes3x3Block(nn.Module):
    """Full 3x3 residual block for low-res (6x6, 3x3) high-capacity feature maps + HardSE."""

    def __init__(self, cin, cout, stride=1, use_se=True):
        super().__init__()
        self.conv1 = nn.Conv2d(cin, cout, 3, stride=stride, padding=1, bias=False)
        self.bn1 = nn.BatchNorm2d(cout)
        self.conv2 = nn.Conv2d(cout, cout, 3, stride=1, padding=1, bias=False)
        self.bn2 = nn.BatchNorm2d(cout)
        self.se = HardSE(cout, r=4) if use_se else None
        if stride != 1 or cin != cout:
            self.short = nn.Conv2d(cin, cout, 1, stride=stride, padding=0, bias=False)
            self.bn_s = nn.BatchNorm2d(cout)
        else:
            self.short = None
            self.bn_s = None

    def forward(self, x):
        h = hswish(self.bn1(self.conv1(x)))
        h = self.bn2(self.conv2(h))
        if self.se is not None:
            h = self.se(h)
        sc = self.bn_s(self.short(x)) if self.short is not None else x
        return hswish(h + sc)


class MicroFaceNetV2(nn.Module):
    """Hybrid MBConv (24x24, 12x12) + FullRes3x3+SE (6x6, 3x3) Stage-2 Micro-CNN."""

    CONFIGS = {
        # name: (in_sz, stem_c, mb_spec [(cout, exp_c, stride)], res_spec [(cout, stride)], box_hid)
        "microv2_s": (
            48, 20,
            [(24, 48, 1), (40, 96, 2), (40, 96, 1)],         # 24x24 -> 12x12
            [(52, 2), (52, 1), (72, 2), (72, 1)],            # 6x6 -> 3x3 (full 3x3 + SE)
            64,
        ),
        "microv2_m": (
            48, 24,
            [(32, 64, 1), (48, 120, 2), (48, 120, 1)],       # 24x24 -> 12x12
            [(64, 2), (64, 1), (92, 2), (92, 1)],            # 6x6 -> 3x3 (full 3x3 + SE)
            80,
        ),
    }

    def __init__(self, arch="microv2_m", teacher_feat_c=256):
        super().__init__()
        in_sz, stem_c, mb_spec, res_spec, box_hid = self.CONFIGS[arch]
        self.arch = arch
        self.in_sz = in_sz
        self.grid_sz = 3
        self.stem_conv = nn.Conv2d(1, stem_c, 3, stride=2, padding=1, bias=False)
        self.stem_bn = nn.BatchNorm2d(stem_c)

        c = stem_c
        mbs = []
        for cout, exp_c, st in mb_spec:
            mbs.append(MBConvBlock(c, cout, exp_c, stride=st))
            c = cout
        self.mb_blocks = nn.ModuleList(mbs)

        ress = []
        for cout, st in res_spec:
            ress.append(FullRes3x3Block(c, cout, stride=st, use_se=True))
            c = cout
        self.res_blocks = nn.ModuleList(ress)
        self.out_c = c

        self.fc_cls = nn.Linear(c, 1)
        self.fc_box0 = nn.Linear(c * 9, box_hid, bias=False)
        self.bn_box0 = nn.BatchNorm1d(box_hid)
        self.fc_box1 = nn.Linear(box_hid, 4)

        # Training-only 1x1 projector for spatial 3x3 feature-map distillation (NOT exported!)
        self.kd_proj = nn.Conv2d(c, teacher_feat_c, 1, bias=True)

    def forward(self, x, return_feat=False):
        if x.shape[-1] != self.in_sz or x.shape[-2] != self.in_sz:
            x = F.interpolate(x, size=(self.in_sz, self.in_sz), mode="bilinear", align_corners=True)
        h = hswish(self.stem_bn(self.stem_conv(x)))
        for b in self.mb_blocks:
            h = b(h)
        for b in self.res_blocks:
            h = b(h)
        pooled = h.mean(dim=(2, 3))
        logit = self.fc_cls(pooled).squeeze(-1)
        bh = hswish(self.bn_box0(self.fc_box0(h.flatten(1))))
        box4 = self.fc_box1(bh)
        if return_feat:
            return logit, box4, self.kd_proj(h)
        return logit, box4


def count_v2_params_and_macs(model):
    """Exact deployable params (excluding training-only kd_proj, after BN folding) and MACs/crop."""
    nparams = 0
    for name, m in model.named_modules():
        if name.startswith("kd_proj"):
            continue
        if isinstance(m, nn.Conv2d):
            nparams += m.weight.numel() + m.out_channels
        elif isinstance(m, nn.Linear):
            nparams += m.weight.numel() + m.out_features

    macs = [0]
    hooks = []

    def hc(m, inp, out):
        _, _, oh, ow = out.shape
        kh, kw = m.kernel_size
        macs[0] += (m.in_channels // m.groups) * m.out_channels * kh * kw * oh * ow

    def hl(m, inp, out):
        macs[0] += m.in_features * m.out_features

    for name, m in model.named_modules():
        if name.startswith("kd_proj"):
            continue
        if isinstance(m, nn.Conv2d):
            hooks.append(m.register_forward_hook(hc))
        elif isinstance(m, nn.Linear):
            hooks.append(m.register_forward_hook(hl))
    model.eval()
    with torch.no_grad():
        dev = next(model.parameters()).device
        model(torch.zeros(1, 1, model.in_sz, model.in_sz, device=dev), return_feat=False)
    for h in hooks:
        h.remove()
    return nparams, macs[0]


def _fold_and_q8_conv(conv, bn):
    w = conv.weight.data
    b = conv.bias.data if conv.bias is not None else torch.zeros(conv.out_channels, device=w.device)
    inv_std = bn.weight.data / torch.sqrt(bn.running_var.data + bn.eps)
    w_f = w * inv_std.view(-1, 1, 1, 1)
    b_f = (b - bn.running_mean.data) * inv_std + bn.bias.data
    max_abs = w_f.abs().amax(dim=(1, 2, 3), keepdim=True).clamp(min=1e-8)
    scale = max_abs / 127.0
    conv.weight.data.copy_(torch.round(w_f / scale).clamp(-127.0, 127.0) * scale)
    conv.bias = nn.Parameter(b_f.clone())
    bn.weight.data.fill_(1.0); bn.bias.data.zero_()
    bn.running_mean.data.zero_(); bn.running_var.data.fill_(1.0); bn.eps = 0.0


def _fold_and_q8_lin(lin, bn=None):
    w = lin.weight.data
    b = lin.bias.data if lin.bias is not None else torch.zeros(lin.out_features, device=w.device)
    if bn is not None:
        inv_std = bn.weight.data / torch.sqrt(bn.running_var.data + bn.eps)
        w = w * inv_std.view(-1, 1)
        b = (b - bn.running_mean.data) * inv_std + bn.bias.data
        bn.weight.data.fill_(1.0); bn.bias.data.zero_()
        bn.running_mean.data.zero_(); bn.running_var.data.fill_(1.0); bn.eps = 0.0
    max_abs = w.abs().amax(dim=1, keepdim=True).clamp(min=1e-8)
    scale = max_abs / 127.0
    lin.weight.data.copy_(torch.round(w / scale).clamp(-127.0, 127.0) * scale)
    lin.bias = nn.Parameter(b.clone())


def fold_bn_and_fake_quant_v2_int8(model):
    """Deep copy with all BN folded + per-channel symmetric INT8 weight quantization."""
    m = copy.deepcopy(model).eval()
    _fold_and_q8_conv(m.stem_conv, m.stem_bn)
    for b in m.mb_blocks:
        _fold_and_q8_conv(b.pw_exp, b.bn1)
        _fold_and_q8_conv(b.dw, b.bn2)
        _fold_and_q8_conv(b.pw_proj, b.bn3)
    for b in m.res_blocks:
        _fold_and_q8_conv(b.conv1, b.bn1)
        _fold_and_q8_conv(b.conv2, b.bn2)
        if b.short is not None:
            _fold_and_q8_conv(b.short, b.bn_s)
        if b.se is not None:
            _fold_and_q8_lin(b.se.fc1)
            _fold_and_q8_lin(b.se.fc2)
    _fold_and_q8_lin(m.fc_cls)
    _fold_and_q8_lin(m.fc_box0, m.bn_box0)
    _fold_and_q8_lin(m.fc_box1)
    return m
