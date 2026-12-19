# Changelog

## 0.5.0 (unreleased)

- Set `geometric` to false on a frame member to keep it elastic in full and chord-only
  P-Δ analyses. The default is true. Rust struct literals that specify every field
  must add `geometric: true` to retain the previous behavior.
