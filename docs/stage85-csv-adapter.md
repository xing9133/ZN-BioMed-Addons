# Stage 8.5.2 CSV adapter

Generic UTF-8 comma-separated CSV adapter with BOM and quoted fields. Explicitly map group, sample, field, qc, reason (for exclusions), and value or numerator/denominator. Use field-level summary rows, not object rows. Add sample IDs and QC decisions manually to a copy of the export. No guessing native ZN headers. Excel-compatible CSV protects formula-like strings; not XLSX. Native desktop export compatibility and GUI pending.
