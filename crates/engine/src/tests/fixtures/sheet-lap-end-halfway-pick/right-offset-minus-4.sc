{
  "format": "solidcraft/96",
  "format_pending": [
    "construction-axis-reverse",
    "cut-largest-piece-keeps-name",
    "drawn-material-profile-default",
    "feature-body-selection",
    "form-frozen-points",
    "frame-joint-plates"
  ],
  "name": "Untitled",
  "units": "mm",
  "params": [],
  "features": [
    {
      "id": 1,
      "name": "Box1",
      "suppressed": false,
      "body_names": [
        "Plate"
      ],
      "requested_body_names": [
        "Plate"
      ],
      "param_names": [
        "d1",
        "d2",
        "d3"
      ],
      "type": "box",
      "corner": [0.0, 0.0, 0.0],
      "length": "100",
      "width": "60",
      "height": "2",
      "operation": "new_body"
    },
    {
      "id": 2,
      "name": "ConvertToSheetMetal1",
      "suppressed": false,
      "body_names": [
        "Plate"
      ],
      "face_names": [
        "F1:+z"
      ],
      "type": "sheet_convert",
      "body": "Plate",
      "face": [50.0, 30.0, 2.0]
    },
    {
      "id": 3,
      "name": "EdgeFlange1",
      "suppressed": false,
      "param_names": [
        "d4",
        "d5"
      ],
      "edge_names": [
        "F1:+z|F2:side(F1:+z|F1:-y)",
        "F1:+z|F2:side(F1:+y|F1:+z)"
      ],
      "type": "sheet_flange",
      "edges": [
        [50.0, 0.0, 2.0],
        [50.0, 60.0, 2.0]
      ],
      "height": "20",
      "angle": "90 deg",
      "position": "inside"
    },
    {
      "id": 4,
      "name": "EdgeFlange2",
      "suppressed": false,
      "param_names": [
        "d6",
        "d7"
      ],
      "edge_names": [
        "F1:+z|F2:side(F1:+z|F1:-x)",
        "F1:+z|F2:side(F1:+x|F1:+z)"
      ],
      "type": "sheet_flange",
      "edges": [
        [0.0, 30.0, 2.0],
        [100.0, 30.0, 2.0]
      ],
      "height": "20",
      "angle": "90 deg",
      "position": "inside"
    },
    {
      "id": 5,
      "name": "CornerJoin1",
      "suppressed": false,
      "type": "sheet_corner_join",
      "covering": "F4:bend.inner#2|F4:top#2",
      "covered": "F3:bend.inner#1|F3:top#1",
      "kind": "full_overlap"
    },
    {
      "id": 6,
      "name": "EdgeFlange3",
      "suppressed": false,
      "param_names": [
        "d8",
        "d9",
        "d10",
        "d11"
      ],
      "edge_names": [
        "F4:bottom#2|F4:end1#2"
      ],
      "type": "sheet_flange",
      "edges": [
        [99.0, 0.0, 12.0]
      ],
      "height": "10",
      "angle": "90",
      "radius": "2",
      "position": "outside",
      "offset": "-4"
    }
  ],
  "next_id": 7,
  "next_component_color_index": 0,
  "sheet": {
    "rules": [
      {
        "name": "Test",
        "thickness": "2 mm",
        "k_factor": "0.44",
        "bend_radius": "2 mm",
        "relief_width": "Thickness",
        "relief_depth": "Thickness * 0.5",
        "corner_relief": "Thickness * 4.0",
        "corner_relief_shape": "notch",
        "hem_gap": "0.01 mm",
        "gap": "0.5 mm"
      }
    ],
    "active": "Test"
  }
}