# Data flow and security boundary

```
OT zone (site owned)                | DMZ (site owned)            | IT / cloud zone (this software)
drives, AGC, HGC, loopers, trips -> | historian mirror, read-only | -> CSV export, approved and redacted -> replay API -> desk
        ^                           |                             |
        +-- no path exists from this software back to the mill ---+
```
CORS limits which web page may call the API; it does not identify a user. Before private use add an authenticating proxy, encryption, audit retention, a dependency review and an incident plan. Do not upload raw production data to unapproved hosting.
