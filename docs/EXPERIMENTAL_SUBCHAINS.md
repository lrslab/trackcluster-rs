# Experimental support for short chains

Patch 02 changes the native splice-junction merge. The feature is disabled
in a normal build. Build two binaries from the same source with separate
target directories to compare them.

```bash
cargo build --locked --release --bin trackcluster --target-dir target/control
cargo build --locked --release --bin trackcluster --target-dir target/experiment \
  --features protect-supported-subchains
```

The rule can preserve a shorter 5′ suffix against a weak longer extension.
It requires at least five exact raw reads, at least a tenfold advantage over
all longer extensions together, and agreement of both ends on the same reads.
Stricter configured minima still apply. Annotated chains and annotated
extensions keep precedence. Site correction and subsequent filtering can
still remove a protected chain.

Use separate output roots for the two builds. The run manifest records the
enabled feature and invalidates conflicting native caches. Record the binary
hash in any comparison. Build the default distribution without
`--all-features`, which also enables this experiment. Evaluate exact-chain
recovery, false short fragments and per-model counts before considering any
change to the default.
