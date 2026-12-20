# Program inputs

`shared_tool.json` is the serialized six-node program from
`benchmarks.gradients.architecture.control("shared_tool").spec_json`.
Python checks the fixture against the authored graph. Native history and
work-count tests use the same input with radius 1.5 and placement 4.

`fillet_all.json` follows the same procedure with `control("fillet_all")`.
Use width 10 and radius 1.5 for the two-node fillet reference.
