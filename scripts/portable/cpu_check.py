"""Load the bundled native libraries and compare a fixed CPU example with the reference build."""
import pandas
import pysam
import scipy.linalg
import sklearn.metrics
import torch

from mimicneoai.immunogenicity.model import NewBiLSTM

print("CPU dependencies:", torch.__version__, pandas.__version__, pysam.__version__,
      scipy.__version__, sklearn.__version__)
torch.set_num_threads(1)
torch.manual_seed(31)
model = NewBiLSTM(
    vocab_size=22, embedding_dim=12, hidden_dim_x1=8, hidden_dim_x2=4,
    output_dim=2, n_layers=2, bidirectional=True, dropout=0.0, pad_idx=0,
    x2_dim=25, physchem_fusion="legacy_concat",
).eval()
with torch.inference_mode():
    output = model(torch.randint(1, 21, (8, 20)), torch.randn(8, 25))

# Fixed synthetic inputs and random weights, not a trained model.
expected = torch.tensor([
    [-0.10234499, 0.07997648], [-0.08880993, 0.06487261],
    [-0.08610421, 0.02677421], [-0.18493502, 0.16263504],
    [0.00615711, -0.02141815], [0.15770841, 0.03733940],
    [0.02501185, 0.07074249], [-0.03119096, 0.21819033],
])
torch.testing.assert_close(output, expected, rtol=1e-5, atol=1e-6)
print("CPU forward pass matches the reference build.")
