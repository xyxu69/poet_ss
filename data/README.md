# Empirical inputs

Simulations generate their own data and do not require WRDS.

The empirical entry expects the complete local contract at `data/empirical/contract_documented/`. It includes raw and validated return/quality panels, membership, calendar, risk-free returns, event ledgers, manifests and indexed source evidence. The core can be loaded without these files, but empirical fitting requires them.

The original contract contains 47 files (141,289,626 bytes). The current native reader uses 41 distinct files through 42 input roles; six additional files preserve preparation provenance. Keep the full contract together. The broader internal data package also includes supporting documentation and audit evidence.

These observations originate from licensed WRDS/CRSP/Compustat products. The public GitHub checkout includes no observation files in this directory; the authors' local complete package includes the reviewed inputs. Readers must have appropriate access and follow applicable redistribution terms. The original study used the vendor extraction of 2026-11-24; a fresh download may differ.

The [preparation scripts and instructions](../supplement/data_preparation/README.md) provide 51 read-only queries, the original builders, the [contract schema](../supplement/data_preparation/schema/CONTRACT.md), and a local rebuild/audit entry. They contain no credentials and make no database connection automatically. Exact recovery of the historical data is conditional on obtaining the corresponding licensed records and reviewed evidence.
