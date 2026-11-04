"""CNN-BiLSTM with attention for CRISPR-Cas9 off-target prediction.

Input is one 20x16 matrix per candidate site: twenty spacer positions, and at
each position a one-hot over the sixteen (guide base, target base) pairs.

The three stages do different jobs:

* convolutions read local context -- a mismatch next to another mismatch is
  not the same as an isolated one, which is the clustering term the MIT score
  approximates with a single hand-written formula;
* the bidirectional LSTM carries information along the spacer in both
  directions, so a PAM-proximal mismatch can modulate how a distal one is
  read;
* attention produces one weight per position, which is both how the model
  pools the sequence into a decision and the only part of it a reader can
  inspect.  The weights are returned so they can be plotted against the known
  seed-region biology.

The model is deliberately small (~100k parameters) because the training set
after filtering is ~27k rows.
"""
from __future__ import annotations

import torch
from torch import nn

SPACER_LENGTH = 20
PAIR_CHANNELS = 16


class PositionAttention(nn.Module):
    """Additive attention over spacer positions with a learned query."""

    def __init__(self, hidden: int, attention_dim: int = 64) -> None:
        super().__init__()
        self.project = nn.Linear(hidden, attention_dim)
        self.query = nn.Linear(attention_dim, 1, bias=False)

    def forward(self, sequence: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        # sequence: (batch, positions, hidden)
        energy = self.query(torch.tanh(self.project(sequence))).squeeze(-1)
        weights = torch.softmax(energy, dim=1)
        pooled = torch.bmm(weights.unsqueeze(1), sequence).squeeze(1)
        return pooled, weights


class OffTargetNet(nn.Module):
    def __init__(
        self,
        conv_channels: int = 64,
        lstm_hidden: int = 48,
        dropout: float = 0.3,
    ) -> None:
        super().__init__()
        self.conv = nn.Sequential(
            nn.Conv1d(PAIR_CHANNELS, conv_channels, kernel_size=3, padding=1),
            nn.BatchNorm1d(conv_channels),
            nn.ReLU(),
            nn.Conv1d(conv_channels, conv_channels, kernel_size=3, padding=1),
            nn.BatchNorm1d(conv_channels),
            nn.ReLU(),
            nn.Dropout(dropout),
        )
        self.lstm = nn.LSTM(
            conv_channels, lstm_hidden, batch_first=True, bidirectional=True
        )
        self.attention = PositionAttention(lstm_hidden * 2)
        self.head = nn.Sequential(
            nn.Dropout(dropout),
            nn.Linear(lstm_hidden * 2, 32),
            nn.ReLU(),
            nn.Linear(32, 1),
        )

    def forward(
        self, x: torch.Tensor, return_attention: bool = False
    ) -> torch.Tensor | tuple[torch.Tensor, torch.Tensor]:
        # x: (batch, positions, channels) -> conv wants (batch, channels, positions)
        features = self.conv(x.transpose(1, 2)).transpose(1, 2)
        sequence, _ = self.lstm(features)
        pooled, weights = self.attention(sequence)
        logits = self.head(pooled).squeeze(-1)
        if return_attention:
            return logits, weights
        return logits


def count_parameters(model: nn.Module) -> int:
    return sum(p.numel() for p in model.parameters() if p.requires_grad)
