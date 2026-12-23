from torch.optim import Adam


def get_optimizer(model, lr_params):
    """Keep the fusion and prediction heads separate from pretrained layers."""
    head_params, pretrained_params = [], []
    for name, param in model.named_parameters():
        # Keep the unused graph_pred_linear in the model for old checkpoints.
        if not param.requires_grad or name.startswith('graph_pred_linear.'):
            continue
        if name.startswith(('pred_head.', 'attn.')):
            head_params.append(param)
        else:
            pretrained_params.append(param)

    return Adam([
        {'params': head_params, 'lr': float(lr_params['finetune_lr'])},
        {'params': pretrained_params, 'lr': float(lr_params['pretrain_lr'])},
    ], weight_decay=float(lr_params['decay']))
